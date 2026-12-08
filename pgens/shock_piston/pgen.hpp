#ifndef PROBLEM_GENERATOR_H
#define PROBLEM_GENERATOR_H

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "traits/pgen.h"
#include "utils/error.h"
#include "utils/numeric.h"

#include "archetypes/field_setter.h"
#include "archetypes/moving_window.h"
#include "archetypes/piston.h"
#include "archetypes/utils.h"
#include "framework/containers/particles.h"
#include "framework/domain/domain.h"
#include "framework/domain/metadomain.h"
#include "framework/parameters/parameters.h"
#include "kernels/pushers/context.h"

#include <algorithm>
#include <cmath>
#include <utility>

/*
 * Shock driven by a moving piston into a uniform plasma at rest.
 *
 *   x_min                                                          x_max
 *   |                                                                |
 *   |  piston -->     downstream     |  shock -->      upstream       |
 *   |    |||   (moves with v_piston) |           (at rest, B0, T)     |
 *   |    |||::::::::::::::::::::::::::|...............................|
 *        ^                           ^
 *   x_min + v_piston * (t - t_start) ~ (r / (r - 1)) * v_piston * t
 *
 * - The upstream plasma is a uniform, drifting-free electron-ion Maxwellian,
 *   threaded by a uniform magnetic field B0 (so E = 0 initially).
 * - The piston is a reflecting wall for particles (arch::Piston), moving to
 *   +x at v_piston from x_min. It is equivalent to the reflecting-wall setup
 *   with an inflow speed v_in = v_piston, but observed from the upstream rest
 *   frame.
 * - The region behind the piston is empty of plasma and stays (nearly)
 *   field-free: the frozen-in magnetic flux is swept along with the plasma
 *   into the downstream, so no special field treatment is needed there.
 * - The x_max boundary: particles are reflected (keeps the at-rest
 *   Maxwellian intact) and fields are matched to the initial upstream fields
 *   (absorbs whatever runs ahead of the shock).
 *
 * Moving window (`setup.moving_window = true`):
 *
 *   x_min                                                  x_max
 *   |piston -->    downstream    |  shock -->    upstream    |<- fresh plasma
 *   |||:::::::::::::::::::::::::::|..........................|
 *    ^ stays within N_GHOSTS cells of x_min
 *
 * - The box moves with the piston: every time the piston has advanced
 *   N_GHOSTS cells, fields and particles are shifted back by N_GHOSTS cells
 *   (arch::MoveWindow). The empty cells behind the piston are dropped, and a
 *   slab of fresh upstream plasma (at rest, same T, B0, E = 0) is added at
 *   x_max.
 * - At every shift the plasma within `refresh_width` of x_max (default: the
 *   MATCH layer width) gets new momenta drawn from the upstream Maxwellian
 *   (positions and particle number unchanged). In the window frame the
 *   upstream flows through the box at -v_piston, so every parcel would
 *   otherwise cross the whole MATCH layer, whose field damping cools the
 *   electrons (by ~13% in the 1D test, ds = 20 d_e).
 * - The box only has to hold the downstream (growing as (v_shock - v_piston) t)
 *   plus an upstream buffer, instead of the whole distance the shock travels.
 * - The window position is a function of time only, so restarts work.
 *
 * Conventions (see shock_piston.toml / params.py):
 * - species #1 are electrons, species #2 are ions;
 * - `temperature` is kT_e / (m_e c^2), `temperature_ratio` is T_i / T_e;
 * - `piston_velocity` is the piston 3-velocity in units of c;
 * - `Bmag` is in units of B0 (larmor0 is the Larmor radius of u = 1 in B0).
 */

namespace user {
  using namespace ntt;

  template <Dimension D>
  struct InitFields {
    /*
      Uniform magnetic field, plasma at rest -> E = 0.

      @param bmag: magnetic field strength [B0]
      @param btheta: angle between B and the shock normal (x) [deg]
      @param bphi: azimuthal angle of B around x (0 -> B in x-z plane) [deg]
    */
    InitFields(real_t bmag, real_t btheta, real_t bphi)
      : Bmag { bmag }
      , Btheta { btheta * static_cast<real_t>(convert::deg2rad) }
      , Bphi { bphi * static_cast<real_t>(convert::deg2rad) } {}

    Inline auto bx1(const coord_t<D>&) const -> real_t {
      return Bmag * math::cos(Btheta);
    }

    Inline auto bx2(const coord_t<D>&) const -> real_t {
      return Bmag * math::sin(Btheta) * math::sin(Bphi);
    }

    Inline auto bx3(const coord_t<D>&) const -> real_t {
      return Bmag * math::sin(Btheta) * math::cos(Bphi);
    }

    Inline auto ex1(const coord_t<D>&) const -> real_t {
      return ZERO;
    }

    Inline auto ex2(const coord_t<D>&) const -> real_t {
      return ZERO;
    }

    Inline auto ex3(const coord_t<D>&) const -> real_t {
      return ZERO;
    }

  private:
    const real_t Bmag, Btheta, Bphi;
  };

  template <SimEngine::type S, class M>
  struct PGen {
    static constexpr auto D { M::Dim };
    // compatibility traits for the problem generator
    static constexpr auto engines {
      ::traits::pgen::compatible_with<SimEngine::SRPIC> {}
    };
    static constexpr auto metrics {
      ::traits::pgen::compatible_with<Metric::Minkowski> {}
    };
    static constexpr auto dimensions {
      ::traits::pgen::compatible_with<Dim::_1D, Dim::_2D, Dim::_3D> {}
    };

    const SimulationParams& params;
    Metadomain<S, M>&       metadomain;

    // domain properties (initial box; the window moves x_min/x_max)
    const real_t global_xmin, global_xmax, dx0;
    const real_t dt;
    // plasma properties
    const real_t temperature, temperature_ratio;
    // piston properties
    const real_t piston_velocity, piston_start;
    // magnetic field
    const real_t  Bmag, Btheta, Bphi;
    InitFields<D> init_flds;
    // moving window following the piston
    const bool    moving_window;
    // width at x_max in which the plasma is re-thermalized to the upstream
    // temperature at every window shift (default: the MATCH layer width)
    const real_t  refresh_width;
    // window shift [cells]: equal to the ghost-zone width, so that MPI
    // subdomains split along x can be shifted with their ghost cells
    static constexpr int window_shift { static_cast<int>(N_GHOSTS) };

    PGen(const SimulationParams& p, Metadomain<S, M>& m)
      : params { p }
      , metadomain { m }
      , global_xmin { metadomain.mesh().extent(in::x1).first }
      , global_xmax { metadomain.mesh().extent(in::x1).second }
      , dx0 { (global_xmax - global_xmin) /
              static_cast<real_t>(metadomain.mesh().n_active(in::x1)) }
      , dt { params.template get<real_t>("algorithms.timestep.dt") }
      , temperature { params.template get<real_t>("setup.temperature") }
      , temperature_ratio { params.template get<real_t>(
          "setup.temperature_ratio",
          ONE) }
      , piston_velocity { params.template get<real_t>("setup.piston_velocity") }
      , piston_start { params.template get<real_t>("setup.piston_start", ZERO) }
      , Bmag { params.template get<real_t>("setup.Bmag", ONE) }
      , Btheta { params.template get<real_t>("setup.Btheta", ZERO) }
      , Bphi { params.template get<real_t>("setup.Bphi", ZERO) }
      , init_flds { Bmag, Btheta, Bphi }
      , moving_window { params.template get<bool>("setup.moving_window", false) }
      , refresh_width { params.template get<real_t>(
          "setup.refresh_width",
          params.contains("grid.boundaries.match.ds")
            ? params.template get<boundaries_t<real_t>>(
                "grid.boundaries.match.ds")[0].second
            : ZERO) } {
      raise::ErrorIf(piston_velocity <= ZERO or piston_velocity >= ONE,
                     "shock_piston: setup.piston_velocity must be in (0, 1)",
                     HERE);
      raise::ErrorIf(temperature < ZERO or temperature_ratio < ZERO,
                     "shock_piston: temperatures must be non-negative",
                     HERE);
    }

    // used by the MATCH field boundary at x_max: relax to the upstream state
    auto MatchFields(simtime_t) const -> InitFields<D> {
      return init_flds;
    }

    void InitPrtls(Domain<S, M>& domain) {
      // uniform plasma at rest everywhere: n_e = n_i = n0 / 2
      // (ppc0 counts both species together)
      arch::InjectUniformMaxwellians<S, M>(
        params,
        domain,
        ONE,
        { temperature, temperature_ratio * temperature },
        { 1, 2 });
    }

    // distance the piston has travelled at time t [physical units]
    auto PistonTravel(simtime_t time) const -> double {
      return static_cast<double>(piston_velocity) *
             std::max(time - static_cast<double>(piston_start), 0.0);
    }

    // number of cells the window has been shifted by at the end of a step that
    // ends at `time`: whole multiples of window_shift that the piston has
    // crossed (a function of time only, so it survives restarts)
    auto WindowCells(simtime_t time) const -> long {
      const auto cells = static_cast<long>(
        std::floor(PistonTravel(time) / static_cast<double>(dx0)));
      return (cells / window_shift) * window_shift;
    }

    // piston position [physical units] at time t
    auto PistonPosition(simtime_t time) const -> real_t {
      if (moving_window) {
        // offset from the current window edge, from exact cell counts (the
        // shifted mesh extent accumulates round-off in single precision)
        const auto offset = PistonTravel(time) -
                            static_cast<double>(WindowCells(time)) *
                              static_cast<double>(dx0);
        return metadomain.mesh().extent(in::x1).first + static_cast<real_t>(offset);
      }
      return std::min(global_xmin + static_cast<real_t>(PistonTravel(time)),
                      global_xmax);
    }

    struct CustomPrtlUpdate {
      real_t x_piston; // piston position at the start of the timestep
      real_t v_piston; // piston 3-velocity [c]

      Inline void operator()(prtlidx_t                        p,
                             const kernel::sr::PusherContext& ctx,
                             const kernel::sr::PusherBoundaries<M::Dim>&,
                             const ParticleArrays& particles,
                             const M&              metric) const {
        // left piston (pushes in +x), all species are massive
        arch::Piston<M>(p, ctx.dt, particles, metric, x_piston, v_piston, true, true);
      }
    };

    template <class DOM>
    auto CustomParticleUpdate(simtime_t time, spidx_t, DOM&) const {
      const auto x_p    = PistonPosition(time);
      // stop the piston before it starts, and once it leaves the box
      const auto moving = (static_cast<real_t>(time) >= piston_start) and
                          (moving_window or (x_p < global_xmax));
      return CustomPrtlUpdate { x_p, moving ? piston_velocity : ZERO };
    }

    void CustomPostStep(timestep_t, simtime_t time, Domain<S, M>& domain) {
      if (not moving_window) {
        return;
      }
      // the step just taken moved the piston to x_p(time + dt)
      const auto shift = WindowCells(time + static_cast<simtime_t>(dt)) -
                         WindowCells(time);
      if (shift <= 0) {
        return;
      }
      raise::ErrorIf(shift != window_shift,
                     "shock_piston: piston moved more than one window shift "
                     "in a single step",
                     HERE);

      // all plasma is ahead of the piston, i.e. beyond the cells that are
      // about to be dropped; remove anything left there just in case, so
      // that no live particle ends up outside the box
      if (domain.mesh.prtl_bc()[0].first != PrtlBC::SYNC) {
        for (auto& species : domain.species) {
          auto i1  = species.i1;
          auto tag = species.tag;
          Kokkos::parallel_for(
            "DropBehindPiston",
            species.rangeActiveParticles(),
            Lambda(prtlidx_t p) {
              if (i1(p) < window_shift) {
                tag(p) = ParticleTag::dead;
              }
            });
        }
      }

      // shift fields and particles back by window_shift cells, move the box
      arch::MoveWindow<M, in::x1>(domain, metadomain, window_shift);

      // only the subdomain at the global x_max holds the new slab
      const bool at_xmax = (domain.mesh.prtl_bc()[0].second != PrtlBC::SYNC);
      const auto x_edge  = domain.mesh.extent(in::x1).second;
      const auto slab_dx = static_cast<real_t>(window_shift) * dx0;

      // new slab: upstream fields
      if (at_xmax) {
        boundaries_t<real_t> slab;
        boundaries_t<bool>   incl_ghosts;
        for (auto d { 0u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          if (d == 0) {
            slab.emplace_back(x_edge - slab_dx, x_edge);
            incl_ghosts.emplace_back(false, true);
          } else {
            slab.push_back(Range::All);
            incl_ghosts.emplace_back(true, true);
          }
        }
        const auto range = domain.mesh.ExtentToRange(slab, incl_ghosts);
        tuple_t<ncells_t, M::Dim> r_min { 0 }, r_max { 0 };
        for (auto d { 0u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          r_min[d] = range[d].first;
          r_max[d] = range[d].second;
        }
        Kokkos::parallel_for("ResetWindowFields",
                             CreateRangePolicy<M::Dim>(r_min, r_max),
                             arch::SetEMFields_kernel<S, M, decltype(init_flds)> {
                               domain.fields.em,
                               init_flds,
                               domain.mesh.metric });
      }
      metadomain.CommunicateFields(domain, Comm::E | Comm::B);

      // refresh zone: give the plasma within refresh_width of x_max new
      // momenta from the upstream Maxwellian (positions and particle number
      // are untouched). In the window frame the upstream flows through the
      // box at -v_piston, so every parcel crosses the whole MATCH layer on its
      // way to the shock, and the field damping there cools the electrons.
      if (refresh_width > ZERO) {
        const auto zone_min = metadomain.mesh().extent(in::x1).second -
                              refresh_width;
        const real_t temps[2] = { temperature, temperature_ratio * temperature };
        for (auto s { 0u }; s < 2u; ++s) {
          auto&      species = domain.species[s];
          const auto maxwellian = arch::energy_dist::Maxwellian<M::Dim, M::CoordType>(
            domain.random_pool(),
            temps[s] / species.mass());
          auto       i1     = species.i1;
          auto       dx1    = species.dx1;
          auto       ux1    = species.ux1;
          auto       ux2    = species.ux2;
          auto       ux3    = species.ux3;
          auto       tag    = species.tag;
          const auto metric = domain.mesh.metric;
          Kokkos::parallel_for(
            "RethermalizeUpstream",
            species.rangeActiveParticles(),
            Lambda(prtlidx_t p) {
              if (tag(p) != ParticleTag::alive) {
                return;
              }
              coord_t<M::Dim> x_Ph { ZERO };
              x_Ph[0] = metric.template convert<1, Crd::Cd, Crd::Ph>(
                static_cast<real_t>(i1(p)) + static_cast<real_t>(dx1(p)));
              if (x_Ph[0] <= zone_min) {
                return;
              }
              vec_t<Dim::_3D> u { ZERO };
              maxwellian(x_Ph, u);
              ux1(p) = u[0];
              ux2(p) = u[1];
              ux3(p) = u[2];
            });
        }
      }

      // new slab: fresh plasma at rest. InjectUniform injects
      // floor(ppc * cells) particles, so a little slack keeps round-off in
      // the slab width from dropping one (in 1D, one particle is ~1/64 of a
      // slab, i.e. a ~1.5% density deficit in all the injected plasma).
      if (at_xmax) {
        real_t ncol = HALF * params.template get<real_t>("particles.ppc0");
        for (auto d { 1u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          ncol *= static_cast<real_t>(domain.mesh.n_active(static_cast<in>(d)));
        }
        const auto slack = std::min(static_cast<real_t>(0.01), HALF / ncol);
        boundaries_t<real_t> slab;
        for (auto d { 0u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          if (d == 0) {
            slab.emplace_back(x_edge - slab_dx - slack * dx0, x_edge);
          } else {
            slab.push_back(Range::All);
          }
        }
        arch::InjectUniformMaxwellians<S, M>(
          params,
          domain,
          ONE,
          { temperature, temperature_ratio * temperature },
          { 1, 2 },
          { std::vector<real_t> { ZERO, ZERO, ZERO },
            std::vector<real_t> { ZERO, ZERO, ZERO } },
          false,
          slab);
      }
    }
  };
} // namespace user

#endif
