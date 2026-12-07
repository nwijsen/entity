#ifndef PROBLEM_GENERATOR_H
#define PROBLEM_GENERATOR_H

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "traits/pgen.h"
#include "utils/error.h"
#include "utils/numeric.h"

#include "archetypes/piston.h"
#include "archetypes/utils.h"
#include "framework/containers/particles.h"
#include "framework/domain/domain.h"
#include "framework/domain/metadomain.h"
#include "framework/parameters/parameters.h"
#include "kernels/pushers/context.h"

#include <algorithm>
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

    // domain properties
    const real_t global_xmin, global_xmax;
    // plasma properties
    const real_t temperature, temperature_ratio;
    // piston properties
    const real_t piston_velocity, piston_start;
    // magnetic field
    const real_t  Bmag, Btheta, Bphi;
    InitFields<D> init_flds;

    PGen(const SimulationParams& p, Metadomain<S, M>& m)
      : params { p }
      , metadomain { m }
      , global_xmin { metadomain.mesh().extent(in::x1).first }
      , global_xmax { metadomain.mesh().extent(in::x1).second }
      , temperature { params.template get<real_t>("setup.temperature") }
      , temperature_ratio { params.template get<real_t>(
          "setup.temperature_ratio",
          ONE) }
      , piston_velocity { params.template get<real_t>("setup.piston_velocity") }
      , piston_start { params.template get<real_t>("setup.piston_start", ZERO) }
      , Bmag { params.template get<real_t>("setup.Bmag", ONE) }
      , Btheta { params.template get<real_t>("setup.Btheta", ZERO) }
      , Bphi { params.template get<real_t>("setup.Bphi", ZERO) }
      , init_flds { Bmag, Btheta, Bphi } {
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

    // piston position [physical units] at time t
    auto PistonPosition(simtime_t time) const -> real_t {
      const auto t_move = std::max(static_cast<real_t>(time) - piston_start,
                                   ZERO);
      return std::min(global_xmin + piston_velocity * t_move, global_xmax);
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
                          (x_p < global_xmax);
      return CustomPrtlUpdate { x_p, moving ? piston_velocity : ZERO };
    }
  };
} // namespace user

#endif
