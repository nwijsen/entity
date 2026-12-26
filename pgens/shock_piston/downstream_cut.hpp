#ifndef SHOCK_PISTON_DOWNSTREAM_CUT_HPP
#define SHOCK_PISTON_DOWNSTREAM_CUT_HPP

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "arch/mpi_aliases.h"
#include "utils/error.h"
#include "utils/numeric.h"

#include "archetypes/piston.h"
#include "framework/containers/particles.h"
#include "framework/domain/domain.h"
#include "framework/parameters/parameters.h"
#include "kernels/particle_shapes.hpp"

#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

#include <array>
#include <cmath>
#include <string>

/*
 * The parts from which PGen cuts the downstream (setup.downstream_length):
 *
 *   before   | piston --> :::::::::::::::::::::|  shock -->        |
 *   after           (removed)   | wall --> ::::|  shock -->              |
 *
 * Used with every particle treatment at the wall:
 * - FindFront: where the shock is, which decides when to cut.
 * - RemoveBehind: takes plasma out and keeps div E = rho.
 * - HoldFieldsBehind: the fields behind the wall, which balance the magnetic
 *   pressure of the downstream.
 *
 * These three are for 1D and 2D, with positions in cells from the box edge x_min.
 * In 2D the field ahead of the wall is taken row by row, so that structure along y
 * that moves with the wall stays as it is. y must be periodic and not split
 * between MPI ranks.
 *
 * The particle treatment itself is chosen by setup.cut_particles (up to the first
 * cut the piston drives the shock and always reflects). So far there is one:
 * - "wall" (WallParticles): particles reflect off the wall, as off the piston.
 */

namespace user {
  using namespace ntt;

  enum class CutParticles {
    wall
  };

  inline auto CutParticlesFrom(const std::string& name) -> CutParticles {
    raise::ErrorIf(name != "wall",
                   "shock_piston: setup.cut_particles must be \"wall\"",
                   HERE);
    return CutParticles::wall;
  }

  // "wall": particles reflect in the rest frame of the wall (arch::Piston). If
  // the species has a real payload, it gets the time of its last reflection
  // (0: none), to follow the particles that have been at the wall.
  template <class M>
  struct WallParticles {
    real_t x, v; // wall position (physical) at the start of the step, velocity
    real_t time; // end of the step
    bool   label;

    Inline void operator()(prtlidx_t             p,
                           real_t                dt,
                           const ParticleArrays& particles,
                           const M&              metric) const {
      if (label and arch::CrossesPiston<M>(p, dt, particles, metric, x, v, true)) {
        particles.pld_r(p, 0) = time;
      }
      // left piston (pushes in +x), all species are massive
      arch::Piston<M>(p, dt, particles, metric, x, v, true, true);
    }
  };

  // sum over all MPI ranks, in place
  template <typename T>
  void SumOverRanks([[maybe_unused]] T* values, [[maybe_unused]] std::size_t n) {
#if defined(MPI_ENABLED)
    MPI_Allreduce(MPI_IN_PLACE,
                  values,
                  static_cast<int>(n),
                  mpi::get_type<T>(),
                  MPI_SUM,
                  MPI_COMM_WORLD);
#endif
  }

  // Shock front: the last column of cells where the ion density, averaged over y
  // and 2 * half_width + 1 columns, exceeds twice the upstream density (0: none).
  template <SimEngine::type S, class M>
  auto FindFront(const Domain<S, M>& domain,
                 ncells_t            n_cells,
                 real_t              upstream_ions_per_column,
                 int                 half_width) -> double {
    array_t<real_t*> ions { "ions_per_column", n_cells };
    auto             scatter = Kokkos::Experimental::create_scatter_view(ions);
    const auto&      species = domain.species[1];
    const auto       i1      = species.i1;
    const auto       weight  = species.weight;
    const auto       tag     = species.tag;
    const auto       offset  = static_cast<int>(domain.offset_ncells()[0]);
    Kokkos::parallel_for(
      "CountIons",
      species.rangeActiveParticles(),
      Lambda(prtlidx_t p) {
        if (tag(p) == ParticleTag::alive) {
          auto access             = scatter.access();
          access(i1(p) + offset) += weight(p);
        }
      });
    Kokkos::Experimental::contribute(ions, scatter);
    auto ions_h = Kokkos::create_mirror_view(ions);
    Kokkos::deep_copy(ions_h, ions);
    SumOverRanks(ions_h.data(), n_cells);

    const auto n     = static_cast<long>(n_cells);
    const auto width = static_cast<long>(2 * half_width + 1);
    double     sum { 0.0 }; // ions in the columns [i, i + width)
    for (auto i { n - 1 }; i >= 0; --i) {
      sum += static_cast<double>(ions_h(i));
      if (i + width < n) {
        sum -= static_cast<double>(ions_h(i + width));
      }
      if (i + width <= n and
          sum > 2.0 * static_cast<double>(upstream_ions_per_column) *
                  static_cast<double>(width)) {
        return static_cast<double>(i + half_width) + 0.5;
      }
    }
    return 0.0;
  }

  // one 1-2-1 pass over n values, in place; before and after are the neighbours
  // of the first and the last value
  template <class V>
  void Smooth121(const V& values, std::size_t n, double before, double after) {
    for (std::size_t i { 0 }; i < n; ++i) {
      const auto here = values(i);
      const auto next = (i + 1 < n) ? values(i + 1) : after;
      values(i)       = 0.5 * here + 0.25 * (before + next);
      before          = here;
    }
  }

  // Remove all particles behind x_cut and, from E_x, the field of their charge,
  // so that div E = rho still holds. E_x stays the same ahead of them (in 1D it
  // becomes uniform behind x_cut). The charge is weighted like the current that
  // builds up E_x: the deposit's shape, then the filter, then the factor of
  // CurrentsAmpere_kernel. Returns the number of particles removed per species,
  // and how many of the ions carry a wall label.
  template <SimEngine::type S, class M>
  auto RemoveBehind(Domain<S, M>&           domain,
                    const SimulationParams& params,
                    ncells_t                n_cells,
                    double                  x_cut) -> std::array<npart_t, 3> {
    static constexpr unsigned short O { (SHAPE_ORDER > 0) ? SHAPE_ORDER : 1 };
    // charge on the nodes of the whole box, x ghosts included (one row in 1D)
    const auto        n_rows = static_cast<int>(domain.mesh.n_active(in::x2));
    array_t<double**> charge { "removed_charge",
                               n_cells + 2 * N_GHOSTS,
                               static_cast<ncells_t>(n_rows) };
    const auto        offset = static_cast<int>(domain.offset_ncells()[0]);
    const auto        i_cut  = static_cast<int>(std::floor(x_cut)) - offset;
    const auto        dx_cut = static_cast<prtldx_t>(x_cut - std::floor(x_cut));
    std::array<npart_t, 3> removed { 0, 0, 0 };
    for (auto s { 0u }; s < 2u; ++s) {
      const auto& species = domain.species[s];
      const auto  i1      = species.i1;
      const auto  dx1     = species.dx1;
      const auto  i2      = species.i2;
      const auto  dx2     = species.dx2;
      const auto  weight  = species.weight;
      const auto  tag     = species.tag;
      const auto  label   = species.pld_r;
      const auto  labels  = (s == 1u) and (species.npld_r() > 0);
      const auto  q       = static_cast<real_t>(species.charge());
      Kokkos::parallel_reduce(
        "RemoveBehind",
        species.rangeActiveParticles(),
        Lambda(prtlidx_t p, npart_t & n, npart_t & n_label) {
          if (tag(p) != ParticleTag::alive or i1(p) > i_cut or
              (i1(p) == i_cut and dx1(p) >= dx_cut)) {
            return;
          }
          int    i_min, j_min { 0 }, n_y { 1 };
          real_t shape_x[O + 1], shape_y[O + 1] { ONE };
          prtl_shape::order<false, O>(i1(p),
                                      static_cast<real_t>(dx1(p)),
                                      i_min,
                                      shape_x);
          if (M::Dim == Dim::_2D) {
            n_y = O + 1;
            prtl_shape::order<false, O>(i2(p),
                                        static_cast<real_t>(dx2(p)),
                                        j_min,
                                        shape_y);
          }
          for (auto i { 0 }; i <= static_cast<int>(O); ++i) {
            for (auto j { 0 }; j < n_y; ++j) {
              Kokkos::atomic_add(
                &charge(i_min + i + offset + static_cast<int>(N_GHOSTS),
                        (j_min + j + n_rows) % n_rows), // periodic
                static_cast<double>(q * weight(p) * shape_x[i] * shape_y[j]));
            }
          }
          tag(p)  = ParticleTag::dead;
          n      += 1;
          if (labels and label(p, 0) > ZERO) {
            n_label += 1;
          }
        },
        removed[s],
        removed[2]);
    }
    SumOverRanks(removed.data(), removed.size());

    auto charge_h = Kokkos::create_mirror_view(charge);
    Kokkos::deep_copy(charge_h, charge);
    const auto n = charge_h.extent(0);
    SumOverRanks(charge_h.data(), charge_h.size());
    // the filter: along x (no charge beyond the box) and along y (periodic; no
    // change in 1D)
    const auto passes = params.template get<unsigned short>(
      "algorithms.current_filters");
    for (auto pass { 0u }; pass < passes; ++pass) {
      for (auto j { 0 }; j < n_rows; ++j) {
        Smooth121(Kokkos::subview(charge_h, Kokkos::ALL, j), n, 0.0, 0.0);
      }
      for (std::size_t i { 0 }; i < n; ++i) {
        const auto column = Kokkos::subview(charge_h, i, Kokkos::ALL);
        Smooth121(column, column.extent(0), column(n_rows - 1), column(0));
      }
    }
    // E_x(i + 1/2) of a row gains what the removed charge at all its nodes beyond
    // i took away
    const auto factor = params.template get<real_t>("scales.q0") /
                        (params.template get<real_t>("scales.B0") *
                         params.template get<real_t>("scales.V0"));
    for (auto j { 0 }; j < n_rows; ++j) {
      double beyond { 0.0 };
      for (auto i { n }; i-- > 0;) {
        const auto here  = charge_h(i, j);
        charge_h(i, j)   = static_cast<double>(factor) * beyond;
        beyond          += here;
      }
    }
    Kokkos::deep_copy(charge, charge_h);
    auto EM = domain.fields.em;
    if constexpr (M::Dim == Dim::_1D) {
      Kokkos::parallel_for(
        "RemoveChargeField",
        CreateRangePolicy<Dim::_1D>({ 0 }, { domain.mesh.n_all(in::x1) }),
        Lambda(cellidx_t i1) {
          EM(i1, em::ex1) += static_cast<real_t>(
            charge(static_cast<int>(i1) + offset, 0));
        });
    } else if constexpr (M::Dim == Dim::_2D) {
      Kokkos::parallel_for(
        "RemoveChargeField",
        CreateRangePolicy<Dim::_2D>(
          { 0, 0 },
          { domain.mesh.n_all(in::x1), domain.mesh.n_all(in::x2) }),
        Lambda(cellidx_t i1, cellidx_t i2) {
          // the y ghosts belong to rows on the other side
          const auto j = (static_cast<int>(i2) - static_cast<int>(N_GHOSTS) + n_rows) %
                         n_rows;
          EM(i1, i2, em::ex1) += static_cast<real_t>(
            charge(static_cast<int>(i1) + offset, j));
        });
    }
    return removed;
  }

  // B_y or B_z (comp) of row i2 at the node i_wall, from a straight line through the
  // five cells ahead of it (least squares). Their mean is the field 2.5 cells ahead:
  // with that, structure along y slips through the wall.
  Inline auto FieldAtWall(const ndfield_t<Dim::_2D, 6>& EM,
                          ncells_t                      i_wall,
                          ncells_t                      i2,
                          idx_t                         comp) -> real_t {
    constexpr real_t weights[] { static_cast<real_t>(0.7),
                                 static_cast<real_t>(0.45),
                                 static_cast<real_t>(0.2),
                                 static_cast<real_t>(-0.05),
                                 static_cast<real_t>(-0.3) };
    real_t b { ZERO };
    for (auto i { 0u }; i < 5u; ++i) {
      b += weights[i] * EM(i_wall + i, i2, comp);
    }
    return b;
  }

  // Fields behind a wall at x_wall that moves at v: those of a perfect
  // conductor moving with it, E_t = -v x B_t, with the B_t just ahead of the
  // wall. With only E_t = 0 at the CONDUCTOR boundary, the gap would lose its
  // flux within a few window shifts, and the field ahead would expand into it.
  // - 1D (B_t: mean of five cells): this E_t is uniform, so B_t behind the wall
  //   stays what it is, the downstream's. E_x is the field of the plasma's charge:
  //   it is not touched.
  // - 2D (B_t: FieldAtWall of each row): this E_y varies along y. E_x takes up the
  //   change, from the wall towards x_min, so that div E = rho still holds. As that
  //   E_x would make B_z drift, B_z is held too (it does not enter div B). B_x and
  //   B_y change by curl E only, which keeps div B (but for the cell at x_min, where
  //   CONDUCTOR sets B_x = 0): field lines that cross the wall move with it.
  // The y ghosts are up to date before and after.
  template <SimEngine::type S, class M>
  void HoldFieldsBehind(Domain<S, M>& domain, double x_wall, real_t v) {
    if (domain.mesh.prtl_bc()[0].first == PrtlBC::SYNC) {
      return; // the wall is in the first rank
    }
    static constexpr ncells_t n_average { 5 };
    // last E_t node (at integer x) behind the wall
    const auto                i_wall = static_cast<ncells_t>(x_wall) + N_GHOSTS;
    raise::ErrorIf(i_wall + n_average > domain.mesh.n_active(in::x1) + N_GHOSTS,
                   "shock_piston: the wall must be in the first MPI rank: use "
                   "fewer ranks or a smaller setup.window_lag",
                   HERE);
    auto EM = domain.fields.em;
    if constexpr (M::Dim == Dim::_1D) {
      real_t b2 { ZERO }, b3 { ZERO };
      Kokkos::parallel_reduce(
        "FieldAtWall",
        CreateRangePolicy<Dim::_1D>({ i_wall }, { i_wall + n_average }),
        Lambda(cellidx_t i1, real_t & sum2, real_t & sum3) {
          sum2 += EM(i1, em::bx2);
          sum3 += EM(i1, em::bx3);
        },
        b2,
        b3);
      const auto e2 = v * b3 / static_cast<real_t>(n_average);
      const auto e3 = -v * b2 / static_cast<real_t>(n_average);
      Kokkos::parallel_for(
        "HoldFieldsBehind",
        CreateRangePolicy<Dim::_1D>({ 0 }, { i_wall + 1 }),
        Lambda(cellidx_t i1) {
          EM(i1, em::ex2) = e2;
          EM(i1, em::ex3) = e3;
        });
    } else if constexpr (M::Dim == Dim::_2D) {
      // from B_t to the held E_t (the arrays hold contravariant components: E_x,
      // E_y, B_x and B_y are divided by dx)
      const auto dx     = domain.mesh.metric.get_dx();
      const auto to_e2  = v / dx;
      const auto to_e3  = -v * dx;
      const auto n_rows = domain.mesh.n_active(in::x2);
      const auto rows   = CreateRangePolicy<Dim::_1D>({ 0 },
                                                    { domain.mesh.n_all(in::x2) });
      Kokkos::parallel_for(
        "HoldExBehind",
        rows,
        Lambda(cellidx_t i2) {
          const auto below = (i2 > 0) ? (i2 - 1) : (n_rows - 1);
          // E_y minus that of the row below: held, and (in the loop) as it was
          const auto held = to_e2 * FieldAtWall(EM, i_wall, i2, em::bx3) -
                            to_e2 * FieldAtWall(EM, i_wall, below, em::bx3);
          real_t change { ZERO };
          for (auto i1 { i_wall }; i1 > 0; --i1) {
            change += held - (EM(i1, i2, em::ex2) - EM(i1, below, em::ex2));
            EM(i1 - 1, i2, em::ex1) += change;
          }
        });
      Kokkos::parallel_for(
        "HoldFieldsBehind",
        rows,
        Lambda(cellidx_t i2) {
          const auto b2 = FieldAtWall(EM, i_wall, i2, em::bx2);
          const auto b3 = FieldAtWall(EM, i_wall, i2, em::bx3);
          for (ncells_t i1 { 0 }; i1 <= i_wall; ++i1) {
            EM(i1, i2, em::ex2) = to_e2 * b3;
            EM(i1, i2, em::ex3) = to_e3 * b2;
            if (i1 < i_wall) {
              EM(i1, i2, em::bx3) = b3;
            }
          }
        });
    }
  }

} // namespace user

#endif // SHOCK_PISTON_DOWNSTREAM_CUT_HPP
