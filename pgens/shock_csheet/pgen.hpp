#ifndef PROBLEM_GENERATOR_H
#define PROBLEM_GENERATOR_H

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "traits/pgen.h"
#include "utils/error.h"
#include "utils/numeric.h"

#include "archetypes/energy_dist.h"
#include "archetypes/field_setter.h"
#include "archetypes/moving_window.h"
#include "archetypes/particle_injector.h"
#include "archetypes/piston.h"
#include "archetypes/utils.h"
#include "framework/containers/particles.h"
#include "framework/domain/domain.h"
#include "framework/domain/metadomain.h"
#include "framework/parameters/parameters.h"
#include "kernels/pushers/context.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

/*
 * Shock driven by a piston into a magnetised plasma that holds a current sheet.
 *
 *   x_min                                  x_cs                   x_max
 *   |  piston -->    downstream  | shock --> |       upstream          |
 *   |    |||:::::::::::::::::::::|...........||.......................|
 *                                  B_y = -B0      B_y = +B0
 *
 * pgens/shock_piston (piston, moving window, MATCH layer, refresh band, restart
 * guard: see its header) with an upstream that depends on position. The initial
 * state, the MATCH target at x_max, the fields and particles of every new
 * window slab and the refresh band all take it from struct Upstream.
 *
 * setup.csheet_geometry:
 * - "facing": sheet plane normal along x, centred at x_cs, facing the shock.
 * - "none":   no sheet, the uniform upstream of shock_piston (control run).
 *
 * Equilibrium: a Harris sheet in a uniform background at rest,
 *
 *   B_y(x) = B tanh((x - x_cs) / L),    B_z = Bg,    E = 0,
 *   n(x)   = n0 + n_cs sech^2((x - x_cs) / L)         (both species together).
 *
 * In code units the magnetic pressure is B^2 sigma0 / 2 [n0 m_e c^2], with
 * sigma0 = (skindepth0 / larmor0)^2, and Ampere's law for a steady field is
 * dB_y/dx = J_z larmor0 / skindepth0^2 [J in q0 n0 c].
 *
 * 1. Pressure balance. The background pressure is uniform, so the Harris
 *    population makes up for the missing magnetic pressure:
 *      (n_cs / 2) (T_e,cs + T_i,cs) = B^2 sigma0 / 2
 *      -> T_e,cs + T_i,cs = B^2 sigma0 / n_cs,    split by temperature_ratio.
 * 2. Each of its species is in equilibrium with E = 0 if it is a Maxwellian
 *    that drifts along z with
 *      V_s = 2 T_s,cs larmor0 / (q_s B L)       (ions along +z, electrons -z).
 * 3. Ampere's law, (n_cs / 2) (V_i - V_e) = B skindepth0^2 / (larmor0 L),
 *    then holds: it is 2. with 1. inserted.
 * The background carries no current, and B_z along the current exerts no force
 * on it, so both leave the equilibrium exact (for V_s << c).
 *
 * Conventions as in shock_piston: electrons are species 1 and ions species 2,
 * temperature = kT_e / (m_e c^2), temperature_ratio = T_i / T_e (background and
 * sheet). Bmag and Bg are in B0; n_cs is in n0 and, like ppc0, counts both
 * species. README.md has the tests, and what a sheet along x would need.
 */

namespace user {
  using namespace ntt;

  // geometry of the current sheet (setup.csheet_geometry)
  enum class CSheet : uint8_t {
    none,  // no sheet: uniform field at angles Btheta, Bphi (shock_piston)
    facing // normal along x: the sheet faces the shock
  };

  /*
    The upstream as a function of position: the fields, and the shape and
    current direction of the Harris population. A new sheet geometry needs a
    case in each function (and its input checks in PGen); the loaders, the
    refresh band and the MATCH target follow from them.

    @param geometry: current-sheet geometry
    @param bmag: strength of the reversing (or uniform) field [B0]
    @param btheta: angle between B and the shock normal (x) [deg]
    @param bphi: azimuthal angle of B around x (0 -> B in x-z plane) [deg];
                 for the facing sheet the direction of B beyond the sheet
    @param bguide: uniform field along z, added to the above [B0]
    @param x_cs: centre of the sheet
    @param width: half-thickness L of the sheet
  */
  template <Dimension D>
  struct Upstream {
    Upstream(CSheet geometry,
             real_t bmag,
             real_t btheta,
             real_t bphi,
             real_t bguide,
             real_t x_cs,
             real_t width)
      : geometry { geometry }
      , Bmag { bmag }
      , Btheta { btheta * static_cast<real_t>(convert::deg2rad) }
      , Bphi { bphi * static_cast<real_t>(convert::deg2rad) }
      , Bg { bguide }
      , x_cs { x_cs }
      , L { width } {}

    Inline auto bx1(const coord_t<D>&) const -> real_t {
      if (geometry == CSheet::facing) {
        return ZERO;
      }
      return Bmag * math::cos(Btheta);
    }

    Inline auto bx2(const coord_t<D>& x) const -> real_t {
      if (geometry == CSheet::facing) {
        return SIGN(Bphi) * Bmag * math::tanh((x[0] - x_cs) / L);
      }
      return Bmag * math::sin(Btheta) * math::sin(Bphi);
    }

    Inline auto bx3(const coord_t<D>&) const -> real_t {
      if (geometry == CSheet::facing) {
        return Bg;
      }
      return Bmag * math::sin(Btheta) * math::cos(Bphi) + Bg;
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

    // density of the Harris population relative to its peak value n_cs
    Inline auto harris_density(const coord_t<D>& x) const -> real_t {
      if (geometry == CSheet::facing) {
        return ONE / SQR(math::cosh((x[0] - x_cs) / L));
      }
      return ZERO;
    }

    // sign of the current J_z it carries
    Inline auto current_sign(const coord_t<D>&) const -> real_t {
      return SIGN(Bphi);
    }

  private:
    const CSheet geometry;
    const real_t Bmag, Btheta, Bphi, Bg, x_cs, L;
  };

  // density of the Harris population, as arch::InjectNonUniform wants it
  template <Dimension D>
  struct HarrisDensity {
    const Upstream<D> upstream;

    Inline auto operator()(const coord_t<D>& x) const -> real_t {
      return upstream.harris_density(x);
    }
  };

  // momenta of one species of the Harris population: a Maxwellian drifting
  // along z (drift: 4-velocity for a current along +z)
  template <Dimension D>
  struct HarrisMomenta {
    const Upstream<D>          upstream;
    const random_number_pool_t pool;
    const real_t               temperature; // [m_s c^2]
    const real_t               drift;       // [c]

    Inline void operator()(const coord_t<D>& x, vec_t<Dim::_3D>& u) const {
      arch::energy_dist::SampleFromMaxwellian<true>(u,
                                                    pool,
                                                    temperature,
                                                    upstream.current_sign(x) * drift,
                                                    in::x3);
    }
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
    MatchTarget(const Upstream<D>& f) : f { f } {}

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
    const Upstream<D> f;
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
    const real_t Bmag, Btheta, Bphi, Bg;
    // current sheet: geometry, centre, half-thickness L, peak density of the
    // Harris population (both species, [n0])
    const CSheet csheet;
    const real_t x_cs, L_cs, n_cs;
    // upstream fields and Harris population as a function of position
    Upstream<D>  init_flds;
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
      , Bg { params.template get<real_t>("setup.Bg", ZERO) }
      , csheet { PickGeometry(
          params.template get<std::string>("setup.csheet_geometry", "facing")) }
      , x_cs { csheet == CSheet::none ? ZERO
                                      : params.template get<real_t>("setup.x_cs") }
      , L_cs { params.template get<real_t>("setup.L", IonSkinDepth()) }
      , n_cs { params.template get<real_t>("setup.n_cs", ONE) }
      , init_flds { csheet, Bmag, Btheta, Bphi, Bg, x_cs, L_cs }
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
                     "shock_csheet: needs exactly two species, electrons (1) "
                     "and ions (2)",
                     HERE);
      raise::ErrorIf(piston_enabled and
                       (piston_velocity <= ZERO or piston_velocity >= ONE),
                     "shock_csheet: setup.piston_velocity must be in (0, 1)",
                     HERE);
      raise::ErrorIf(temperature < ZERO or temperature_ratio < ZERO,
                     "shock_csheet: temperatures must be non-negative",
                     HERE);
      raise::ErrorIf(moving_window and not piston_enabled,
                     "shock_csheet: the moving window needs the piston",
                     HERE);
      if constexpr (D != Dim::_1D) {
        const auto nd = metadomain.ndomains_per_dim();
        for (auto d { 1u }; d < nd.size(); ++d) {
          raise::ErrorIf(match_at_xmax and nd[d] > 1,
                         "shock_csheet: with MATCH at x_max in 2D/3D, split the "
                         "domain along x only (decomposition = [-1, 1]): the "
                         "layer damps the mean of E_y (E_z) over the whole y (z) "
                         "extent",
                         HERE);
        }
      }
      raise::ErrorIf(window_lag < 0,
                     "shock_csheet: setup.window_lag must be >= 0",
                     HERE);
      raise::ErrorIf(refresh_width < ZERO,
                     "shock_csheet: setup.refresh_width must be >= 0",
                     HERE);
      raise::ErrorIf(refresh_width > ZERO and not(moving_window and match_at_xmax),
                     "shock_csheet: setup.refresh_width needs the moving window "
                     "and a MATCH layer at x_max",
                     HERE);
      if (csheet == CSheet::facing) {
        CheckFacingSheet();
      }
    }

    static auto PickGeometry(const std::string& name) -> CSheet {
      if (name == "facing") {
        return CSheet::facing;
      }
      raise::ErrorIf(name != "none",
                     "shock_csheet: setup.csheet_geometry must be \"facing\" or "
                     "\"none\"",
                     HERE);
      return CSheet::none;
    }

    // d_i of the upstream background, whose ions have density n0 / 2 (needed
    // before the constructor checks that there are ions)
    auto IonSkinDepth() const -> real_t {
      const auto& species = metadomain.species_params();
      return params.template get<real_t>("scales.skindepth0") *
             math::sqrt(TWO * (species.empty() ? 1.0f : species.back().mass()));
    }

    void CheckFacingSheet() const {
      raise::ErrorIf(L_cs <= ZERO or n_cs <= ZERO or Bmag <= ZERO,
                     "shock_csheet: setup.L, n_cs and Bmag must be positive",
                     HERE);
      // no field along x through the sheet: with one, the Harris sheet is not
      // an equilibrium
      raise::ErrorIf(math::abs(Btheta - static_cast<real_t>(90)) >
                         static_cast<real_t>(1e-3) or
                       math::abs(math::abs(Bphi) - static_cast<real_t>(90)) >
                         static_cast<real_t>(1e-3),
                     "shock_csheet: the facing sheet needs setup.Btheta = 90 and "
                     "Bphi = 90 (B_y = B tanh((x - x_cs) / L)) or -90 (reversed); "
                     "a guide field along z is setup.Bg",
                     HERE);
      raise::ErrorIf(
        metadomain.mesh().flds_bc()[0].first == FldsBC::PERIODIC,
        "shock_csheet: a single facing sheet cannot be periodic along x",
        HERE);
      // tanh and sech^2 are within 2e-4 of their far values at 5 L. After a
      // restart the window has moved on, which can leave room for a wider layer
      const auto moved = moving_window
                           ? static_cast<real_t>(WindowCells(
                               params.template get<simtime_t>(
                                 "checkpoint.start_time"))) *
                               dx0
                           : ZERO;
      const auto x_end = xmax0 + moved - (match_at_xmax ? match_width : ZERO);
      raise::ErrorIf(x_cs - FIVE * L_cs < xmin0 or x_cs + FIVE * L_cs > x_end,
                     "shock_csheet: the sheet must be well inside the initial box: "
                     "keep x_cs at least 5 L from x_min and from x_max (or the "
                     "MATCH layer there)",
                     HERE);
      for (auto s { 0u }; s < 2u; ++s) {
        raise::ErrorIf(math::abs(HarrisDrift(s)) >= ONE,
                       "shock_csheet: the sheet is too thin: carrying its current "
                       "would take drifts faster than light",
                       HERE);
      }
    }

    // temperature of species s (0: electrons, 1: ions) of the Harris
    // population [m_e c^2]: pressure balance (1. in the header)
    auto HarrisTemperature(unsigned int s) const -> real_t {
      const auto t_tot = SQR(Bmag) *
                         params.template get<real_t>("scales.sigma0") / n_cs;
      return t_tot * (s == 0u ? ONE : temperature_ratio) / (ONE + temperature_ratio);
    }

    // its drift velocity along z [c], for a current along +z (2. in the header)
    auto HarrisDrift(unsigned int s) const -> real_t {
      return TWO * HarrisTemperature(s) *
             params.template get<real_t>("scales.larmor0") /
             (metadomain.species_params()[s].charge() * Bmag * L_cs);
    }

    auto HarrisMaxwellian(Domain<S, M>& domain, unsigned int s) const
      -> HarrisMomenta<D> {
      const auto v = HarrisDrift(s);
      return HarrisMomenta<D> { init_flds,
                                domain.random_pool(),
                                HarrisTemperature(s) / domain.species[s].mass(),
                                v / math::sqrt(ONE - SQR(v)) };
    }

    // Harris population in `box` (default: the whole domain), on top of the
    // uniform background
    void InjectHarris(Domain<S, M>& domain, const boundaries_t<real_t>& box = {}) const {
      if (csheet == CSheet::none) {
        return;
      }
      arch::InjectNonUniform<S, M, HarrisMomenta<D>, HarrisMomenta<D>, HarrisDensity<D>>(
        params,
        domain,
        { 1, 2 },
        { HarrisMaxwellian(domain, 0u), HarrisMaxwellian(domain, 1u) },
        HarrisDensity<D> { init_flds },
        n_cs,
        false,
        box);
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
      // uniform background at rest everywhere: n_e = n_i = n0 / 2
      // (ppc0 counts both species together)
      arch::InjectUniformMaxwellians<S, M>(
        params,
        domain,
        ONE,
        { temperature, temperature_ratio * temperature },
        { 1, 2 });
      InjectHarris(domain);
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

    // new momenta from the local upstream distribution for all plasma with
    // x_lo <= x < x_hi (positions and particle number are kept): the background
    // Maxwellian, or the Harris one with its share of the local density
    void Rethermalize(Domain<S, M>& domain, real_t x_lo, real_t x_hi) const {
      const real_t temps[2] = { temperature, temperature_ratio * temperature };
      for (auto s { 0u }; s < 2u; ++s) {
        auto&      species    = domain.species[s];
        const auto maxwellian = arch::energy_dist::Maxwellian<M::Dim, M::CoordType>(
          domain.random_pool(),
          temps[s] / species.mass());
        const auto harris   = HarrisMaxwellian(domain, s);
        const auto upstream = init_flds;
        const auto n_peak   = n_cs;
        const auto pool     = domain.random_pool();
        auto       i1       = species.i1;
        auto       i2       = species.i2;
        auto       i3       = species.i3;
        auto       dx1      = species.dx1;
        auto       dx2      = species.dx2;
        auto       dx3      = species.dx3;
        auto       ux1      = species.ux1;
        auto       ux2      = species.ux2;
        auto       ux3      = species.ux3;
        auto       tag      = species.tag;
        const auto metric   = domain.mesh.metric;
        Kokkos::parallel_for(
          "RethermalizeBand",
          species.rangeActiveParticles(),
          Lambda(prtlidx_t p) {
            // (captured here, since nvcc cannot do it inside `if constexpr`)
            (void)i2, (void)i3, (void)dx2, (void)dx3;
            if (tag(p) != ParticleTag::alive) {
              return;
            }
            coord_t<M::Dim> x_Ph { ZERO };
            x_Ph[0] = metric.template convert<1, Crd::Cd, Crd::Ph>(
              static_cast<real_t>(i1(p)) + static_cast<real_t>(dx1(p)));
            if (x_Ph[0] < x_lo or x_Ph[0] >= x_hi) {
              return;
            }
            if constexpr (M::Dim != Dim::_1D) {
              x_Ph[1] = metric.template convert<2, Crd::Cd, Crd::Ph>(
                static_cast<real_t>(i2(p)) + static_cast<real_t>(dx2(p)));
            }
            if constexpr (M::Dim == Dim::_3D) {
              x_Ph[2] = metric.template convert<3, Crd::Cd, Crd::Ph>(
                static_cast<real_t>(i3(p)) + static_cast<real_t>(dx3(p)));
            }
            bool       in_sheet { false };
            const auto n_harris = n_peak * upstream.harris_density(x_Ph);
            if (n_harris > ZERO) {
              auto rand_gen = pool.get_state();
              in_sheet      = Random<real_t>(rand_gen) * (ONE + n_harris) < n_harris;
              pool.free_state(rand_gen);
            }
            vec_t<Dim::_3D> u { ZERO };
            if (in_sheet) {
              harris(x_Ph, u);
            } else {
              maxwellian(x_Ph, u);
            }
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
        "shock_csheet: the window position does not match setup.window_lag. "
        "A restart reads [setup] from the checkpoint's meta-*.toml: set "
        "window_lag there to the run's value",
        HERE);
      // the step just taken moved the piston to x_p(time + dt)
      const auto shift = WindowCells(time + static_cast<simtime_t>(dt)) -
                         WindowCells(time);
      if (shift <= 0) {
        return;
      }
      raise::ErrorIf(shift != window_shift,
                     "shock_csheet: piston moved more than one window shift "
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

      // new slab: upstream fields at the slab's position. ExtentToRange takes
      // every cell the extent touches: start half a cell inside the slab, so
      // that round-off in x_edge cannot add a column that already holds
      // plasma (its E_x would be reset, leaving a charge behind)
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

      // refresh band at the inner edge of the MATCH layer (see shock_piston)
      if (refresh_width > ZERO) {
        const auto edge = metadomain.mesh().extent(in::x1).second - match_width;
        Rethermalize(domain, edge, edge + refresh_width);
      }

      // new slab: fresh plasma at rest. InjectUniform injects
      // floor(ppc * cells) particles, so a little slack keeps round-off in
      // the slab width from dropping one (of 192 per species and slab in
      // shock_csheet_window.toml: 0.5% too little plasma in every slab).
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
        // the Harris population is loaded cell by cell: half a cell inside the
        // slab again, for the same reason as above
        slab[0].first = x_edge - slab_dx + HALF * dx0;
        InjectHarris(domain, slab);
      }
    }
  };
} // namespace user

#endif
