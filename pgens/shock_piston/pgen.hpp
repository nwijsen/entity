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
 * Shock driven by a piston into a uniform, magnetised plasma at rest.
 *
 *   x_min                                                        x_max
 *   |  piston -->    downstream     |  shock -->     upstream       |
 *   |    |||::::::::::::::::::::::::::|..............................|
 *
 * - The piston (arch::Piston) is a reflecting wall that moves to +x at
 *   piston_velocity from x_min, from piston_start on: the reflecting-wall
 *   setup seen from the upstream rest frame. The box behind it is empty.
 * - The upstream is an electron-ion Maxwellian at rest in a uniform B0
 *   (E = 0).
 * - At x_max particles are reflected, and a MATCH layer absorbs what runs
 *   ahead of the shock (MatchTarget lists what it damps).
 *
 * Moving window (setup.moving_window): the box follows the piston, so it
 * only holds the downstream and an upstream buffer.
 * - Each time the piston has advanced window_shift (= N_GHOSTS) cells,
 *   fields and particles are shifted back by that much (arch::MoveWindow),
 *   and a slab of fresh upstream plasma and fields is added at x_max.
 * - The window trails the piston by window_lag cells, so that no current
 *   from the plasma at the piston reaches the CONDUCTOR boundary, whose
 *   ghost-cell and filter rules would break div E = rho there.
 * - The upstream now flows through the MATCH layer, which cools it a
 *   little. At every shift, all plasma within refresh_width of the layer's
 *   inner edge gets new momenta from the upstream Maxwellian.
 * - The window position is a function of time only, so restarts work.
 *
 * setup.piston = false: no piston, a uniform plasma at rest (with periodic x
 * boundaries, the numerical-heating test of RESOLUTION.md).
 *
 * Conventions: species 1 are electrons and species 2 ions (exactly two);
 * temperature = kT_e / (m_e c^2) and temperature_ratio = T_i / T_e;
 * piston_velocity is in c; Bmag is in B0. README.md has the tests behind
 * these choices.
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

  /*
    Upstream fields that entity's MATCH kernel relaxes the layer at x_max
    to. Components that hold the plasma's own electric field are left out,
    since damping them breaks Gauss's law: E_x always, E_y in 2D/3D and E_z
    in 3D. In 2D/3D the pgen damps their mean over y (z) instead, which does
    not enter div E (PGen::DampTransverseMeanE).
  */
  template <Dimension D>
  struct MatchTarget {
    MatchTarget(const InitFields<D>& f) : f { f } {}

    Inline auto bx1(const coord_t<D>& x) const -> real_t {
      return f.bx1(x);
    }

    Inline auto bx2(const coord_t<D>& x) const -> real_t {
      return f.bx2(x);
    }

    Inline auto bx3(const coord_t<D>& x) const -> real_t {
      return f.bx3(x);
    }

    Inline auto ex2(const coord_t<D>& x) const -> real_t
      requires(D == Dim::_1D)
    {
      return f.ex2(x);
    }

    Inline auto ex3(const coord_t<D>& x) const -> real_t
      requires(D != Dim::_3D)
    {
      return f.ex3(x);
    }

  private:
    const InitFields<D> f;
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

    // initial box (the window moves the mesh extent) and cell size
    const real_t xmin0, xmax0, dx0;
    const real_t dt;
    // plasma properties
    const real_t temperature, temperature_ratio;
    // piston properties
    const bool   piston_enabled;
    const real_t piston_velocity, piston_start;
    // magnetic field
    const real_t  Bmag, Btheta, Bphi;
    InitFields<D> init_flds;
    // moving window following the piston
    const bool    moving_window;
    // width of the MATCH layer at x_max (0 without one)
    const real_t  match_width;
    // MATCH layer at x_max: in 2D/3D the pgen damps the transverse mean of
    // E_y (E_z) there (DampTransverseMeanE)
    const bool    match_at_xmax;
    // band at the inner edge of the MATCH layer in which the plasma gets
    // new momenta at every shift (window only; see DefaultRefreshWidth)
    const real_t  refresh_width;
    // window shift [cells]: equal to the ghost-zone width, so that MPI
    // subdomains split along x can be shifted with their ghost cells
    static constexpr int window_shift { static_cast<int>(N_GHOSTS) };
    // minimum gap between the window edge (x_min) and the piston [cells]
    const int window_lag;

    PGen(const SimulationParams& p, Metadomain<S, M>& m)
      : params { p }
      , metadomain { m }
      , xmin0 { metadomain.mesh().extent(in::x1).first }
      , xmax0 { metadomain.mesh().extent(in::x1).second }
      , dx0 { (xmax0 - xmin0) /
              static_cast<real_t>(metadomain.mesh().n_active(in::x1)) }
      , dt { params.template get<real_t>("algorithms.timestep.dt") }
      , temperature { params.template get<real_t>("setup.temperature") }
      , temperature_ratio { params.template get<real_t>(
          "setup.temperature_ratio",
          ONE) }
      , piston_enabled { params.template get<bool>("setup.piston", true) }
      , piston_velocity { piston_enabled
                            ? params.template get<real_t>("setup.piston_velocity")
                            : ZERO }
      , piston_start { params.template get<real_t>("setup.piston_start", ZERO) }
      , Bmag { params.template get<real_t>("setup.Bmag", ONE) }
      , Btheta { params.template get<real_t>("setup.Btheta", ZERO) }
      , Bphi { params.template get<real_t>("setup.Bphi", ZERO) }
      , init_flds { Bmag, Btheta, Bphi }
      , moving_window { params.template get<bool>("setup.moving_window", false) }
      , match_width { params.contains("grid.boundaries.match.ds")
                        ? params.template get<boundaries_t<real_t>>(
                            "grid.boundaries.match.ds")[0]
                            .second
                        : ZERO }
      , match_at_xmax { match_width > ZERO and
                        metadomain.mesh().flds_bc()[0].second == FldsBC::MATCH }
      , refresh_width { params.template get<real_t>("setup.refresh_width",
                                                    DefaultRefreshWidth()) }
      , window_lag { params.template get<int>(
          "setup.window_lag",
          static_cast<int>(N_GHOSTS) + 1 +
            static_cast<int>(params.template get<unsigned short>(
              "algorithms.current_filters"))) } {
      raise::ErrorIf(metadomain.species_params().size() != 2,
                     "shock_piston: needs exactly two species, electrons (1) "
                     "and ions (2)",
                     HERE);
      raise::ErrorIf(piston_enabled and
                       (piston_velocity <= ZERO or piston_velocity >= ONE),
                     "shock_piston: setup.piston_velocity must be in (0, 1)",
                     HERE);
      raise::ErrorIf(temperature < ZERO or temperature_ratio < ZERO,
                     "shock_piston: temperatures must be non-negative",
                     HERE);
      raise::ErrorIf(moving_window and not piston_enabled,
                     "shock_piston: the moving window needs the piston",
                     HERE);
      if constexpr (D != Dim::_1D) {
        const auto nd = metadomain.ndomains_per_dim();
        for (auto d { 1u }; d < nd.size(); ++d) {
          raise::ErrorIf(match_at_xmax and nd[d] > 1,
                         "shock_piston: with MATCH at x_max in 2D/3D, split the "
                         "domain along x only (decomposition = [-1, 1]): the "
                         "layer damps the mean of E_y (E_z) over the whole y (z) "
                         "extent",
                         HERE);
        }
      }
      raise::ErrorIf(window_lag < 0,
                     "shock_piston: setup.window_lag must be >= 0",
                     HERE);
      raise::ErrorIf(refresh_width < ZERO,
                     "shock_piston: setup.refresh_width must be >= 0",
                     HERE);
      raise::ErrorIf(refresh_width > ZERO and not(moving_window and match_at_xmax),
                     "shock_piston: setup.refresh_width needs the moving window "
                     "and a MATCH layer at x_max",
                     HERE);
    }

    // Default refresh band: 4 window shifts, or more if electrons at 3 times
    // their thermal speed could cross it between two shifts (when the window
    // is slow compared to the electrons); at most the MATCH layer. None
    // without the window or the layer.
    auto DefaultRefreshWidth() const -> real_t {
      if (not(moving_window and match_at_xmax)) {
        return ZERO;
      }
      const auto slab  = static_cast<real_t>(window_shift) * dx0;
      const auto slabs = std::max(
        static_cast<real_t>(4),
        std::ceil(static_cast<real_t>(3) * math::sqrt(temperature) / piston_velocity));
      return std::min(slabs * slab, match_width);
    }

    // used by the MATCH field boundary at x_max: relax to the upstream state
    auto MatchFields(simtime_t) const -> MatchTarget<D> {
      return MatchTarget<D> { init_flds };
    }

    /*
      MATCH layer at x_max in 2D/3D: damp the mean of E_y (and E_z in 3D) over
      y (and z) towards the upstream value 0, on the cells and with the profile
      of entity's kernel (s = tanh(4 d / ds), d the distance of the E_y node
      from x_max), once per step like the kernel's E damping, which runs just
      before CustomPostStep. That mean never enters div E; the rest holds the
      plasma's own field and stays undamped (see MatchTarget). Every copy of a
      column (y/z ghosts, an MPI ghost column) gets the same change, so no
      communication is needed.
    */
    void DampTransverseMeanE(Domain<S, M>& domain) const {
      if constexpr (D != Dim::_1D) {
        if (not match_at_xmax) {
          return;
        }
        const auto           xg_max = metadomain.mesh().extent(in::x1).second;
        boundaries_t<real_t> box;
        boundaries_t<bool>   incl_ghosts;
        box.emplace_back(xg_max - match_width, xg_max);
        incl_ghosts.emplace_back(false, true);
        for (auto d { 1u }; d < static_cast<unsigned int>(D); ++d) {
          box.push_back(Range::All);
          incl_ghosts.emplace_back(true, true);
        }
        if (not domain.mesh.Intersects(box)) {
          return;
        }
        const auto range = domain.mesh.ExtentToRange(box, incl_ghosts);
        tuple_t<ncells_t, Dim::_1D> r_min { range[0].first }, r_max { range[0].second };
        auto        EM     = domain.fields.em;
        const auto  metric = domain.mesh.metric;
        const auto  ds     = match_width;
        const auto  j_min  = domain.mesh.i_min(in::x2);
        const auto  j_max  = domain.mesh.i_max(in::x2);
        const auto  nj     = static_cast<ncells_t>(EM.extent(1)); // with ghosts
        if constexpr (D == Dim::_2D) {
          const auto norm = ONE / static_cast<real_t>(j_max - j_min);
          Kokkos::parallel_for(
            "DampMeanEy",
            CreateRangePolicy<Dim::_1D>(r_min, r_max),
            Lambda(cellidx_t i1) {
              const auto x = metric.template convert<1, Crd::Cd, Crd::Ph>(COORD(i1));
              const auto s = math::tanh(FOUR * math::abs(x - xg_max) / ds);
              real_t     mean { ZERO };
              for (auto j { j_min }; j < j_max; ++j) {
                mean += EM(i1, j, em::ex2);
              }
              mean *= (ONE - s) * norm;
              for (ncells_t j { 0 }; j < nj; ++j) {
                EM(i1, j, em::ex2) -= mean;
              }
            });
        } else {
          const auto k_min = domain.mesh.i_min(in::x3);
          const auto k_max = domain.mesh.i_max(in::x3);
          const auto nk    = static_cast<ncells_t>(EM.extent(2)); // with ghosts
          const auto norm  = ONE / static_cast<real_t>((j_max - j_min) * (k_max - k_min));
          Kokkos::parallel_for(
            "DampMeanEyEz",
            CreateRangePolicy<Dim::_1D>(r_min, r_max),
            Lambda(cellidx_t i1) {
              const auto x = metric.template convert<1, Crd::Cd, Crd::Ph>(COORD(i1));
              const auto s = math::tanh(FOUR * math::abs(x - xg_max) / ds);
              real_t     mean2 { ZERO }, mean3 { ZERO };
              for (auto j { j_min }; j < j_max; ++j) {
                for (auto k { k_min }; k < k_max; ++k) {
                  mean2 += EM(i1, j, k, em::ex2);
                  mean3 += EM(i1, j, k, em::ex3);
                }
              }
              mean2 *= (ONE - s) * norm;
              mean3 *= (ONE - s) * norm;
              for (ncells_t j { 0 }; j < nj; ++j) {
                for (ncells_t k { 0 }; k < nk; ++k) {
                  EM(i1, j, k, em::ex2) -= mean2;
                  EM(i1, j, k, em::ex3) -= mean3;
                }
              }
            });
        }
      } else {
        (void)domain;
      }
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
    // ends at `time`: whole multiples of window_shift, as many as keep the
    // piston at least window_lag cells ahead of x_min (a function of time
    // only, so it survives restarts). The piston then sits window_lag to
    // window_lag + window_shift cells from x_min.
    auto WindowCells(simtime_t time) const -> long {
      const auto cells = static_cast<long>(std::floor(
                           PistonTravel(time) / static_cast<double>(dx0))) -
                         static_cast<long>(window_lag);
      return (cells > 0) ? (cells / window_shift) * window_shift : 0;
    }

    // piston position [physical units] at time t
    auto PistonPosition(simtime_t time) const -> real_t {
      if (moving_window) {
        // offset from the current window edge, from exact cell counts (the
        // mesh extent is rounded to single precision)
        const auto offset = PistonTravel(time) -
                            static_cast<double>(WindowCells(time)) *
                              static_cast<double>(dx0);
        return metadomain.mesh().extent(in::x1).first + static_cast<real_t>(offset);
      }
      return std::min(xmin0 + static_cast<real_t>(PistonTravel(time)),
                      xmax0);
    }

    struct CustomPrtlUpdate {
      real_t x_piston; // piston position at the start of the timestep
      real_t v_piston; // piston 3-velocity [c]
      bool   enabled;  // false: no piston (setup.piston = false)

      Inline void operator()(prtlidx_t                        p,
                             const kernel::sr::PusherContext& ctx,
                             const kernel::sr::PusherBoundaries<M::Dim>&,
                             const ParticleArrays& particles,
                             const M&              metric) const {
        if (not enabled) {
          return;
        }
        // left piston (pushes in +x), all species are massive
        arch::Piston<M>(p, ctx.dt, particles, metric, x_piston, v_piston, true, true);
      }
    };

    template <class DOM>
    auto CustomParticleUpdate(simtime_t time, spidx_t, DOM&) const {
      if (not piston_enabled) {
        return CustomPrtlUpdate { ZERO, ZERO, false };
      }
      const auto x_p    = PistonPosition(time);
      // stop the piston before it starts, and once it leaves the box
      const auto moving = (static_cast<real_t>(time) >= piston_start) and
                          (moving_window or (x_p < xmax0));
      return CustomPrtlUpdate { x_p, moving ? piston_velocity : ZERO, true };
    }

    // new momenta from the upstream Maxwellian for all plasma with
    // x_lo <= x < x_hi (positions and particle number are kept)
    void Rethermalize(Domain<S, M>& domain, real_t x_lo, real_t x_hi) const {
      const real_t temps[2] = { temperature, temperature_ratio * temperature };
      for (auto s { 0u }; s < 2u; ++s) {
        auto&      species    = domain.species[s];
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
          "RethermalizeBand",
          species.rangeActiveParticles(),
          Lambda(prtlidx_t p) {
            if (tag(p) != ParticleTag::alive) {
              return;
            }
            coord_t<M::Dim> x_Ph { ZERO };
            x_Ph[0] = metric.template convert<1, Crd::Cd, Crd::Ph>(
              static_cast<real_t>(i1(p)) + static_cast<real_t>(dx1(p)));
            if (x_Ph[0] < x_lo or x_Ph[0] >= x_hi) {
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

    void CustomPostStep(timestep_t, simtime_t time, Domain<S, M>& domain) {
      DampTransverseMeanE(domain);
      if (not moving_window) {
        return;
      }
      // the box must sit where WindowCells puts it. After a restart with a
      // different window_lag (or current_filters / shape order, which set its
      // default) it would not, and the piston would be placed inside the
      // plasma. A real mismatch is a whole number of shifts; the box edges
      // only drift by single-precision round-off.
      raise::ErrorIf(
        std::abs(static_cast<double>(metadomain.mesh().extent(in::x1).first) -
                 static_cast<double>(xmin0) -
                 static_cast<double>(WindowCells(time)) * static_cast<double>(dx0)) >
          0.5 * static_cast<double>(window_shift) * static_cast<double>(dx0),
        "shock_piston: the window position does not match setup.window_lag. "
        "A restart reads [setup] from the checkpoint's meta-*.toml: set "
        "window_lag there to the run's value (0 for checkpoints written "
        "before the lag existed)",
        HERE);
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

      // new slab: upstream fields. ExtentToRange takes every cell the extent
      // touches: start half a cell inside the slab, so that round-off in
      // x_edge cannot add a column that already holds plasma (its E_x would
      // be reset, leaving a charge behind)
      if (at_xmax) {
        boundaries_t<real_t> slab;
        boundaries_t<bool>   incl_ghosts;
        for (auto d { 0u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          if (d == 0) {
            slab.emplace_back(x_edge - slab_dx + HALF * dx0, x_edge);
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

      // refresh band at the inner edge of the MATCH layer (see the header)
      if (refresh_width > ZERO) {
        const auto edge = metadomain.mesh().extent(in::x1).second - match_width;
        Rethermalize(domain, edge, edge + refresh_width);
      }

      // new slab: fresh plasma at rest. InjectUniform injects
      // floor(ppc * cells) particles, so a little slack keeps round-off in
      // the slab width from dropping one (in 1D, one particle is ~1/64 of a
      // slab, i.e. a ~1.5% density deficit in all the injected plasma).
      // A workaround for entity's injector: drop it if that rounds instead.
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
