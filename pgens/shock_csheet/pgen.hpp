#ifndef PROBLEM_GENERATOR_H
#define PROBLEM_GENERATOR_H

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "arch/mpi_aliases.h"
#include "traits/pgen.h"
#include "utils/error.h"
#include "utils/formatting.h"
#include "utils/log.h"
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
#include "kernels/particle_shapes.hpp"
#include "kernels/pushers/context.h"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

/*
 * Shock driven by a piston into a magnetised plasma that holds current sheets.
 *
 *   x_min                                  x_cs                   x_max
 *   |  piston -->    downstream  | shock --> |       upstream          |
 *   |    |||:::::::::::::::::::::|...........||.......................|
 *                                  B_y = -B0      B_y = +B0
 *
 * pgens/shock_piston (piston, moving window, MATCH layer, refresh band, stopped
 * ions, restart guard, seed: see its header) with an upstream that depends on
 * position. The initial state, the MATCH target at x_max, the fields and particles
 * of every new window slab and the refresh band all take it from struct Upstream.
 *
 * Every slab brings a random number of Harris pairs. The lines "Harris pairs" in
 * <name>.info add them up, so that the particle number can be checked exactly.
 *
 * setup.csheet_geometry:
 * - "facing": sheet plane normal along x, centred at x_cs, facing the shock.
 * - "tilted": a pair of sheets whose normal is at the angle setup.tilt to x, with
 *             the reversing field in the x-y plane (2D and 3D, see below).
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
 * Tilted sheets have the same equilibrium along their normal (c, s, 0), where
 * c = cos(tilt), s = sin(tilt) and 0 < tilt <= 90 deg (90: sheets along x):
 *
 *   S = (x - x_cs) c + y s,    m = floor(S / D),    u = S - (m + 1/2) D,
 *   B = p Bmag tanh(u / L) (-s, c, 0) + (0, 0, Bg),    p = +1 (even m), -1 (odd m),
 *   n = n0 + n_cs sech^2(u / L),    J_z and the drifts have the sign p.
 *
 * y is periodic and its height holds one pair of opposite polarity p, so the
 * sheets are D = L_y s / 2 apart along their normal. Beyond them B is at
 * theta_Bn from the shock normal, cos(theta_Bn) = s Bmag / sqrt(Bmag^2 + Bg^2).
 * B_x and B_y are taken from A_z = -p Bmag L ln cosh(u / L) at the cell corners,
 * i.e. tanh is averaged over each cell face: div B = 0 then holds on the grid.
 *
 * setup.clock turns the field and the current of tilted sheets about their normal,
 * out of the x-y plane. With t = (-s, c, 0) and z = (0, 0, 1)
 *
 *   B = p Bmag tanh(u / L) [cos(clock) t + sin(clock) z] + Bg e,
 *   e = cos(clock) z - sin(clock) t,    J and the drifts are along p e.
 *
 * B_z depends on u only, so it does not enter div B. The part of Bg in the plane is
 * the same on both sides of a sheet, so theta_Bn is not. Part of the current then
 * runs along x and through x_max, where the wall would stop it: this needs
 *
 * setup.reload_width: at every shift of the window the plasma in the last reload_width
 * at x_max is taken out and the undisturbed upstream is loaded there. This replaces the
 * refresh band and the compensation of stopped ions (see TakeOut and SettleRegion).
 *
 * Conventions as in shock_piston: electrons are species 1 and ions species 2,
 * temperature = kT_e / (m_e c^2), temperature_ratio = T_i / T_e (background and
 * sheet). Bmag and Bg are in B0; n_cs is in n0 and, like ppc0, counts both
 * species. README.md has the tests.
 */

namespace user {
  using namespace ntt;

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

  // geometry of the current sheet (setup.csheet_geometry)
  enum class CSheet : uint8_t {
    none,   // no sheet: uniform field at angles Btheta, Bphi (shock_piston)
    facing, // normal along x: the sheet faces the shock
    tilted  // pair of sheets with the normal at an angle to x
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
    @param x_cs: centre of the sheet; shifts tilted sheets along x
    @param width: half-thickness L of the sheet
    @param tilt: angle between the normal of tilted sheets and x [deg]
    @param clock: turns their field and current about that normal [deg]
    @param height: extent of the box in y, which holds a pair of tilted sheets
    @param dx: cell size
  */
  template <Dimension D>
  struct Upstream {
    Upstream(CSheet geometry,
             real_t bmag,
             real_t btheta,
             real_t bphi,
             real_t bguide,
             real_t x_cs,
             real_t width,
             real_t tilt,
             real_t clock,
             real_t height,
             real_t dx)
      : geometry { geometry }
      , Bmag { bmag }
      , Btheta { btheta * static_cast<real_t>(convert::deg2rad) }
      , Bphi { bphi * static_cast<real_t>(convert::deg2rad) }
      , Bg { bguide }
      , x_cs { x_cs }
      , L { width }
      , c { static_cast<real_t>(std::cos(tilt * convert::deg2rad)) }
      , s { static_cast<real_t>(std::sin(tilt * convert::deg2rad)) }
      , spacing { static_cast<real_t>(
          0.5 * height * std::sin(tilt * convert::deg2rad)) }
      , turned { clock != ZERO }
      , cos_clock { static_cast<real_t>(std::cos(clock * convert::deg2rad)) }
      , sin_clock { static_cast<real_t>(std::sin(clock * convert::deg2rad)) }
      , half_dx { HALF * dx } {}

    Inline auto bx1(const coord_t<D>& x) const -> real_t {
      if (geometry == CSheet::facing) {
        return ZERO;
      }
      if (geometry == CSheet::tilted) {
        const auto b = -s * Bmag * Reversal(x, s * half_dx);
        return turned ? cos_clock * b + sin_clock * s * Bg : b;
      }
      return Bmag * math::cos(Btheta);
    }

    Inline auto bx2(const coord_t<D>& x) const -> real_t {
      if (geometry == CSheet::facing) {
        return SIGN(Bphi) * Bmag * math::tanh((x[0] - x_cs) / L);
      }
      if (geometry == CSheet::tilted) {
        const auto b = c * Bmag * Reversal(x, c * half_dx);
        return turned ? cos_clock * b - sin_clock * c * Bg : b;
      }
      return Bmag * math::sin(Btheta) * math::sin(Bphi);
    }

    Inline auto bx3(const coord_t<D>& x) const -> real_t {
      if (geometry != CSheet::none) {
        return turned ? sin_clock * Bmag * Reversal(x, ZERO) + cos_clock * Bg : Bg;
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
      if (geometry == CSheet::tilted) {
        real_t polarity;
        return ONE / SQR(math::cosh(NearestTilted(x, polarity) / L));
      }
      return ZERO;
    }

    // turns a vector from a sheet with J_z > 0 (or its current along p z) to the
    // direction of the current here: about the normal, by the clock angle
    Inline void Turn(vec_t<Dim::_3D>& v) const {
      if (turned) {
        const auto along_n = c * v[0] + s * v[1];
        const auto along_t = c * v[1] - s * v[0];
        const auto new_t   = cos_clock * along_t - sin_clock * v[2];
        v[2]               = cos_clock * v[2] + sin_clock * along_t;
        v[0]               = c * along_n - s * new_t;
        v[1]               = s * along_n + c * new_t;
      }
    }

    // sign of the current J_z it carries (before it is turned by the clock angle)
    Inline auto current_sign(const coord_t<D>& x) const -> real_t {
      if (geometry == CSheet::tilted) {
        real_t polarity;
        NearestTilted(x, polarity);
        return polarity;
      }
      return SIGN(Bphi);
    }

  private:
    const CSheet geometry;
    const real_t Bmag, Btheta, Bphi, Bg, x_cs, L;
    // tilted sheets: normal (c, s, 0), distance D between two of them
    const real_t c, s, spacing;
    // and the clock angle, if not 0
    const bool   turned;
    const real_t cos_clock, sin_clock;
    const real_t half_dx;

    // distance u from the centre of the nearest tilted sheet along its normal,
    // and the polarity p of that sheet
    Inline auto NearestTilted(const coord_t<D>& x, real_t& polarity) const -> real_t {
      if constexpr (D != Dim::_1D) {
        const auto along_normal = (x[0] - x_cs) * c + x[1] * s;
        const auto m            = math::floor(along_normal / spacing);
        polarity = (m == TWO * math::floor(HALF * m)) ? ONE : -ONE;
        return along_normal - (m + HALF) * spacing;
      } else {
        polarity = ONE;
        return ZERO;
      }
    }

    // p tanh(u / L), averaged over a cell face that reaches from u - d to u + d:
    //   (L / 2d) ln[cosh((u + d) / L) / cosh((u - d) / L)]
    //     = (L / d) atanh[tanh(u / L) tanh(d / L)]
    Inline auto Reversal(const coord_t<D>& x, real_t d) const -> real_t {
      real_t     polarity;
      const auto tanh_u = math::tanh(NearestTilted(x, polarity) / L);
      if (d == ZERO) {
        return polarity * tanh_u;
      }
      return polarity * (L / d) * math::atanh(tanh_u * math::tanh(d / L));
    }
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
  // along z (drift: 4-velocity for a current along +z), or along the turned current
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
      upstream.Turn(u);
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
    // Harris population (both species, [n0]), angle between normal and x, angle of
    // field and current about the normal [deg]
    const CSheet csheet;
    const real_t x_cs, L_cs, n_cs, tilt, clock;
    // upstream fields and Harris population as a function of position
    Upstream<D>  init_flds;
    // moving window following the piston
    const bool    moving_window;
    // width of the MATCH layer at x_max (0 without one)
    const real_t  match_width;
    // MATCH layer at x_max: in 2D/3D the pgen damps the transverse mean of
    // E_y (E_z) there (DampTransverseMeanE)
    const bool    match_at_xmax;
    // columns at x_max whose plasma is taken out at every shift, to load the
    // undisturbed upstream there (0: load the new slab only; see TakeOut)
    const int     reload_cells;
    // band at the inner edge of the MATCH layer in which the plasma gets
    // new momenta at every shift (window only; see DefaultRefreshWidth)
    const real_t  refresh_width;
    // leave one electron-ion pair out of the next slab for every ion from the
    // shock that the band stops
    const bool    compensate_stopped_ions;
    // ions still to be compensated, per row of cells along x (in the subdomain
    // that gets the slab)
    array_t<int*> stopped_ions;
    // for the log: their number, and the pairs left out and the Harris pairs that
    // came in since `count_start`, the start or restart of the run
    npart_t       ions_waiting { 0 }, pairs_left_out { 0 }, harris_pairs { 0 };
    // and, with a reload region, the electrons and the ions taken out at the last
    // shift, and the background pairs and the Harris pairs loaded
    npart_t       reloaded[4] { 0, 0, 0, 0 };
    simtime_t     count_start { -1.0 };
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
      , x_cs { csheet == CSheet::facing
                 ? params.template get<real_t>("setup.x_cs")
                 : (csheet == CSheet::tilted
                      ? params.template get<real_t>("setup.x_cs", ZERO)
                      : ZERO) }
      , L_cs { params.template get<real_t>("setup.L", IonSkinDepth()) }
      , n_cs { params.template get<real_t>("setup.n_cs", ONE) }
      , tilt { csheet == CSheet::tilted
                 ? params.template get<real_t>("setup.tilt")
                 : ZERO }
      , clock { params.template get<real_t>("setup.clock", ZERO) }
      , init_flds { csheet,
                    Bmag,
                    Btheta,
                    Bphi,
                    Bg,
                    x_cs,
                    L_cs,
                    tilt,
                    clock,
                    metadomain.mesh().extent(in::x2).second -
                      metadomain.mesh().extent(in::x2).first,
                    dx0 }
      , moving_window { params.template get<bool>("setup.moving_window", false) }
      , match_width { params.contains("grid.boundaries.match.ds")
                        ? params.template get<boundaries_t<real_t>>(
                            "grid.boundaries.match.ds")[0]
                            .second
                        : ZERO }
      , match_at_xmax { match_width > ZERO and
                        metadomain.mesh().flds_bc()[0].second == FldsBC::MATCH }
      , reload_cells { static_cast<int>(std::lround(
          params.template get<real_t>("setup.reload_width", ZERO) / dx0)) }
      , refresh_width { params.template get<real_t>("setup.refresh_width",
                                                    DefaultRefreshWidth()) }
      , compensate_stopped_ions { params.template get<bool>(
          "setup.compensate_stopped_ions",
          false) }
      , stopped_ions { "stopped_ions", metadomain.mesh().n_active(in::x2) }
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
      CheckReload();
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
      raise::ErrorIf(compensate_stopped_ions and
                       (refresh_width == ZERO or D == Dim::_3D),
                     "shock_csheet: setup.compensate_stopped_ions is for 1D and 2D "
                     "and needs the refresh band (moving window, MATCH layer at "
                     "x_max, setup.refresh_width > 0)",
                     HERE);
      raise::ErrorIf(params.contains("setup.downstream_length"),
                     "shock_csheet: only shock_piston can cut the downstream: remove "
                     "setup.downstream_length",
                     HERE);
      raise::ErrorIf(csheet != CSheet::tilted and params.contains("setup.tilt"),
                     "shock_csheet: setup.tilt needs csheet_geometry = \"tilted\"",
                     HERE);
      raise::ErrorIf(csheet != CSheet::tilted and params.contains("setup.clock"),
                     "shock_csheet: setup.clock needs csheet_geometry = \"tilted\"",
                     HERE);
      if (csheet == CSheet::facing) {
        CheckHarrisSheet();
        CheckFacingSheet();
      } else if (csheet == CSheet::tilted) {
        CheckHarrisSheet();
        CheckTiltedSheets();
      }
      SeedDomains();
    }

    void CheckReload() const {
      const auto width = params.template get<real_t>("setup.reload_width", ZERO);
      if (width == ZERO) {
        // the wall at x_max stops the part of the current along x
        raise::ErrorIf(clock != ZERO and
                         metadomain.mesh().flds_bc()[0].first != FldsBC::PERIODIC,
                       "shock_csheet: setup.clock needs setup.reload_width > 0 (or "
                       "a periodic x): part of the current of the sheets is along x",
                       HERE);
        return;
      }
      raise::ErrorIf(not(moving_window and match_at_xmax) or D != Dim::_2D,
                     "shock_csheet: setup.reload_width is for 2D and needs the "
                     "moving window and a MATCH layer at x_max",
                     HERE);
      raise::ErrorIf(refresh_width != ZERO or compensate_stopped_ions,
                     "shock_csheet: setup.reload_width replaces "
                     "setup.refresh_width and setup.compensate_stopped_ions: remove "
                     "them",
                     HERE);
      raise::ErrorIf(reload_cells < window_shift or 2 * reload_cells > BoxCells(),
                     fmt::format("shock_csheet: setup.reload_width must be between "
                                 "%d cells and half of the box",
                                 window_shift),
                     HERE);
      const auto cell  = static_cast<double>(dx0);
      const auto light = window_shift * cell / static_cast<double>(piston_velocity);
      info::Print(fmt::format("reload region: the last %d columns at x_max (%.2f); "
                              "light goes %.2f between two shifts of the window",
                              reload_cells,
                              reload_cells * cell,
                              light));
      if (reload_cells * cell < light) {
        raise::Warning("shock_csheet: setup.reload_width is smaller than the way of "
                       "light between two shifts of the window: what x_max does to "
                       "the plasma gets out of the reload region",
                       HERE);
      }
    }

    // start the random numbers of the local domains from setup.seed (0: as entity does)
    void SeedDomains() {
      const auto seed = params.template get<int>("setup.seed", 0);
      if (seed == 0) {
        return;
      }
      // upper half of the seed: the lower half tells the domains apart
      metadomain.runOnLocalDomains([seed](auto& domain) {
        domain.random_pool() = random_number_pool_t {
          constant::RandomSeed + (static_cast<std::uint64_t>(seed) << 32) +
          static_cast<std::uint64_t>(domain.index())
        };
      });
    }

    static auto PickGeometry(const std::string& name) -> CSheet {
      if (name == "facing") {
        return CSheet::facing;
      }
      if (name == "tilted") {
        return CSheet::tilted;
      }
      raise::ErrorIf(name != "none",
                     "shock_csheet: setup.csheet_geometry must be \"facing\", "
                     "\"tilted\" or \"none\"",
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

    void CheckHarrisSheet() const {
      raise::ErrorIf(L_cs <= ZERO or n_cs <= ZERO or Bmag <= ZERO,
                     "shock_csheet: setup.L, n_cs and Bmag must be positive",
                     HERE);
      for (auto s { 0u }; s < 2u; ++s) {
        raise::ErrorIf(math::abs(HarrisDrift(s)) >= ONE,
                       "shock_csheet: the sheet is too thin: carrying its current "
                       "would take drifts faster than light",
                       HERE);
      }
    }

    void CheckFacingSheet() const {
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
    }

    void CheckTiltedSheets() const {
      raise::ErrorIf(D == Dim::_1D,
                     "shock_csheet: tilted sheets are for 2D and 3D",
                     HERE);
      raise::ErrorIf(params.contains("setup.Btheta") or
                       params.contains("setup.Bphi"),
                     "shock_csheet: setup.tilt fixes the direction of B: remove "
                     "setup.Btheta and setup.Bphi (a guide field along z is setup.Bg)",
                     HERE);
      raise::ErrorIf(tilt <= ZERO or tilt > static_cast<real_t>(90),
                     "shock_csheet: setup.tilt must be above 0 and at most 90 deg",
                     HERE);
      raise::ErrorIf(clock < ZERO or clock > static_cast<real_t>(90),
                     "shock_csheet: setup.clock must be from 0 to 90 deg",
                     HERE);
      const auto& mesh = metadomain.mesh();
      if constexpr (D != Dim::_1D) {
        raise::ErrorIf(mesh.flds_bc()[1].first != FldsBC::PERIODIC,
                       "shock_csheet: tilted sheets need a periodic y",
                       HERE);
      }
      const auto angle   = tilt * convert::deg2rad;
      const auto height  = static_cast<double>(mesh.extent(in::x2).second -
                                              mesh.extent(in::x2).first);
      const auto spacing = 0.5 * height * std::sin(angle);
      raise::ErrorIf(
        spacing < 9.999 * static_cast<double>(L_cs),
        fmt::format("shock_csheet: tilted sheets must be at least 10 L apart, but "
                    "L_y sin(tilt) / 2 is %.2f L",
                    spacing / static_cast<double>(L_cs)),
        HERE);
      if (mesh.flds_bc()[0].first == FldsBC::PERIODIC) {
        // along x the sheets then repeat with the box, to within 1e-3 cells
        const auto length = static_cast<double>(xmax0 - xmin0);
        const auto pairs  = length * std::cos(angle) / (2.0 * spacing);
        raise::ErrorIf(
          std::abs(pairs - std::round(pairs)) * 2.0 * spacing >
            1e-3 * static_cast<double>(dx0),
          fmt::format("shock_csheet: with periodic x, L_x cos(tilt) must be a "
                      "multiple of L_y sin(tilt). The closest setup.tilt is %.6f",
                      std::atan2(length, std::round(pairs) * height) /
                        convert::deg2rad),
          HERE);
      }
      // beyond a sheet B_x = s (Bg sin(clock) -+ Bmag cos(clock)), for u > 0 and
      // u < 0 if p = +1
      const auto turn     = clock * convert::deg2rad;
      const auto theta_Bn = [&](double side) {
        const auto Bt = Bg * std::sin(turn) - side * Bmag * std::cos(turn);
        return std::acos(std::abs(std::sin(angle) * Bt) / std::hypot(Bmag, Bg)) /
               convert::deg2rad;
      };
      auto text = fmt::format("tilted current sheets: D = %.2f (%.1f L) apart "
                              "along their normal, theta_Bn = %.2f deg",
                              spacing,
                              spacing / static_cast<double>(L_cs),
                              theta_Bn(1.0));
      if (clock != ZERO) {
        text += fmt::format(" where u > 0 and p = +1, %.2f deg on the other side "
                            "of a sheet; field and current turned by %.1f deg",
                            theta_Bn(-1.0),
                            clock);
      }
      info::Print(text);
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
    // uniform background. Returns the number of pairs.
    auto InjectHarris(Domain<S, M>& domain, const boundaries_t<real_t>& box = {}) const
      -> npart_t {
      if (csheet == CSheet::none) {
        return 0;
      }
      const auto n_old = domain.species[0].npart();
      arch::InjectNonUniform<S, M, HarrisMomenta<D>, HarrisMomenta<D>, HarrisDensity<D>>(
        params,
        domain,
        { 1, 2 },
        { HarrisMaxwellian(domain, 0u), HarrisMaxwellian(domain, 1u) },
        HarrisDensity<D> { init_flds },
        n_cs,
        false,
        box);
      return domain.species[0].npart() - n_old;
    }

    // Default refresh band: 4 window shifts, or more if electrons at 3 times
    // their thermal speed could cross it between two shifts (when the window
    // is slow compared to the electrons); at most the MATCH layer. None
    // without the window or the layer, or with a reload region.
    auto DefaultRefreshWidth() const -> real_t {
      if (not(moving_window and match_at_xmax) or reload_cells > 0) {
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
      auto n_harris = InjectHarris(domain);
      if (csheet != CSheet::none) {
        SumOverRanks(&n_harris, 1);
        info::Print(fmt::format("Harris pairs at t = 0.00: %u loaded", n_harris));
      }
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
      bool   label;    // the species has a real payload: the time of a particle's
                       // last reflection off the piston (0: none)
      real_t time;     // end of the timestep

      Inline void operator()(prtlidx_t                        p,
                             const kernel::sr::PusherContext& ctx,
                             const kernel::sr::PusherBoundaries<M::Dim>&,
                             const ParticleArrays& particles,
                             const M&              metric) const {
        if (not enabled) {
          return;
        }
        if (label and arch::CrossesPiston<M>(p,
                                             ctx.dt,
                                             particles,
                                             metric,
                                             x_piston,
                                             v_piston,
                                             true)) {
          particles.pld_r(p, 0) = time;
        }
        // left piston (pushes in +x), all species are massive
        arch::Piston<M>(p, ctx.dt, particles, metric, x_piston, v_piston, true, true);
      }
    };

    template <class DOM>
    auto CustomParticleUpdate(simtime_t time, spidx_t sp, DOM& domain) const {
      if (not piston_enabled) {
        return CustomPrtlUpdate { ZERO, ZERO, false, false, ZERO };
      }
      const auto x_p    = PistonPosition(time);
      // stop the piston before it starts, and once it leaves the box
      const auto moving = (static_cast<real_t>(time) >= piston_start) and
                          (moving_window or (x_p < xmax0));
      return CustomPrtlUpdate { x_p,
                                moving ? piston_velocity : ZERO,
                                true,
                                domain.species[sp - 1].npld_r() > 0,
                                static_cast<real_t>(time) + dt };
    }

    // New momenta from the local upstream distribution for all plasma with
    // x_lo <= x < x_hi (positions and particle number are kept): the background
    // Maxwellian, or the Harris one with its share of the local density. With
    // compensate_stopped_ions this includes the ions from the shock beyond x_hi
    // (fast ones can jump over the band), and stopped_ions counts them.
    void Rethermalize(Domain<S, M>& domain, real_t x_lo, real_t x_hi) const {
      const real_t temps[2] = { temperature, temperature_ratio * temperature };
      for (auto s { 0u }; s < 2u; ++s) {
        auto&      species    = domain.species[s];
        // an ion from the shock is faster than the window, or it would not get
        // here, and than all thermal ions of both populations
        const auto count      = compensate_stopped_ions and (s == 1u);
        const auto hottest    = (csheet == CSheet::none)
                                  ? temps[s]
                                  : std::max(temps[s], HarrisTemperature(s));
        const auto u_shock    = std::max(piston_velocity,
                                      FIVE * math::sqrt(hottest / species.mass()));
        const auto stopped    = stopped_ions;
        const auto labels     = (species.npld_r() > 0);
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
        auto       label    = species.pld_r;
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
            const auto from_shock = count and (ux1(p) > u_shock);
            if (x_Ph[0] < x_lo or (x_Ph[0] >= x_hi and not from_shock)) {
              return;
            }
            if (from_shock) {
              Kokkos::atomic_add(&stopped((M::Dim == Dim::_1D) ? 0 : i2(p)), 1);
              if (labels) {
                label(p, 0) = ZERO; // upstream plasma from now on
              }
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

    // The injector can round a position up to x_max. Such a particle (one of those
    // from n_old on) is in no cell of the box, and if the ranks are balanced in the
    // same step it is lost: put it at the end of the last cell.
    void KeepInside(Domain<S, M>& domain, const npart_t (&n_old)[2]) const {
      const auto ni1  = static_cast<int>(domain.mesh.n_active(in::x1));
      const auto last = static_cast<prtldx_t>(1) -
                        std::numeric_limits<prtldx_t>::epsilon();
      for (auto s { 0u }; s < 2u; ++s) {
        auto& species = domain.species[s];
        auto  i1      = species.i1;
        auto  dx1     = species.dx1;
        Kokkos::parallel_for(
          "KeepInside",
          CreateParticleRangePolicy<Dim::_1D>({ n_old[s] }, { species.npart() }),
          Lambda(prtlidx_t p) {
            if (i1(p) >= ni1) {
              i1(p)  = ni1 - 1;
              dx1(p) = last;
            }
          });
      }
    }

    // Take one pair out of the slab just injected (the particles from n_old on) for
    // every ion in stopped_ions, in the same row. The electron and the ion of a pair
    // are at the same place, so this leaves no charge. Background and Harris pairs
    // count alike, since the band draws all momenta anew from their local mixture.
    // Ions for which a row has too few pairs wait for the next slab. Returns the
    // number of pairs.
    auto LeaveOutPairs(Domain<S, M>& domain, const npart_t (&n_old)[2]) const
      -> npart_t {
      const auto n_e     = n_old[0];
      const auto n_i     = n_old[1];
      auto       tag_e   = domain.species[0].tag;
      auto       tag_i   = domain.species[1].tag;
      const auto i2      = domain.species[1].i2;
      const auto stopped = stopped_ions;
      const auto n_rows  = static_cast<int>(domain.mesh.n_active(in::x2));
      npart_t    left_out { 0 };
      Kokkos::parallel_reduce(
        "LeaveOutPairs",
        CreateParticleRangePolicy<Dim::_1D>({ 0 },
                                            { domain.species[1].npart() - n_i }),
        Lambda(prtlidx_t p, npart_t & n) {
          // round-off can put a new ion on the upper edge, in row n_rows
          const auto row = (M::Dim == Dim::_1D) ? 0 : i2(n_i + p) % n_rows;
          if (Kokkos::atomic_fetch_add(&stopped(row), -1) > 0) {
            tag_e(n_e + p)  = ParticleTag::dead;
            tag_i(n_i + p)  = ParticleTag::dead;
            n              += 1;
          }
        },
        left_out);
      Kokkos::parallel_for(
        "KeepWaitingIons",
        CreateRangePolicy<Dim::_1D>({ 0 }, { domain.mesh.n_active(in::x2) }),
        Lambda(cellidx_t j) { stopped(j) = math::max(stopped(j), 0); });
      return left_out;
    }

    /*
      setup.reload_width: what the wall and the layer at x_max do to the plasma
      (they stop a current along x and turn back ions from the shock) stays in the
      last reload_cells columns, if these are more than light can cross between two
      window shifts. At every shift TakeOut empties them, the undisturbed upstream
      is loaded there, and SettleRegion sets the fields. They replace the refresh
      band and compensate_stopped_ions. The region can lie on several ranks. (2D)
    */

    auto BoxCells() const -> int {
      return static_cast<int>(metadomain.mesh().n_active(in::x1));
    }

    // columns that the charge of a particle reaches, with the passes of the filter
    auto ChargeReach() const -> int {
      return (static_cast<int>(SHAPE_ORDER) + 1) / 2 + 1 +
             static_cast<int>(
               params.template get<unsigned short>("algorithms.current_filters"));
    }

    // Charge at the nodes, smoothed as the currents are, of the first n_species
    // species from i_from up to column i_to of the box: on the host, summed over all
    // ranks. First index: columns, from ChargeReach() ahead of the region to as many
    // beyond x_max.
    auto ChargeAtNodes(const Domain<S, M>& domain,
                       int                 i_from,
                       int                 i_to,
                       unsigned int        n_species) const
      -> array_mirror_t<double**> {
      static constexpr unsigned short O { (SHAPE_ORDER > 0) ? SHAPE_ORDER : 1 };
      const auto n_cols = reload_cells + 2 * ChargeReach();
      const auto n_rows = static_cast<int>(domain.mesh.n_active(in::x2));
      const auto offset = static_cast<int>(domain.offset_ncells()[0]);
      const auto first  = BoxCells() - reload_cells - ChargeReach();
      array_t<double**> charge { "charge_at_nodes",
                                 static_cast<std::size_t>(n_cols),
                                 static_cast<std::size_t>(n_rows) };
      for (auto s { 0u }; s < n_species; ++s) {
        const auto& species = domain.species[s];
        const auto  i1      = species.i1;
        const auto  i2      = species.i2;
        const auto  dx1     = species.dx1;
        const auto  dx2     = species.dx2;
        const auto  weight  = species.weight;
        const auto  tag     = species.tag;
        const auto  q       = static_cast<real_t>(species.charge());
        Kokkos::parallel_for(
          "ChargeAtNodes",
          species.rangeActiveParticles(),
          Lambda(prtlidx_t p) {
            const auto i = i1(p) + offset;
            if (tag(p) != ParticleTag::alive or i < i_from or i >= i_to) {
              return;
            }
            int    k_min, j_min;
            real_t shape_x[O + 1], shape_y[O + 1];
            prtl_shape::order<false, O>(i - first,
                                        static_cast<real_t>(dx1(p)),
                                        k_min,
                                        shape_x);
            prtl_shape::order<false, O>(i2(p),
                                        static_cast<real_t>(dx2(p)),
                                        j_min,
                                        shape_y);
            for (auto a { 0 }; a <= static_cast<int>(O); ++a) {
              const auto k = k_min + a;
              if (k < 0 or k >= n_cols) {
                continue;
              }
              for (auto b { 0 }; b <= static_cast<int>(O); ++b) {
                Kokkos::atomic_add(
                  &charge(k, (j_min + b + n_rows) % n_rows),
                  static_cast<double>(q * weight(p) * shape_x[a] * shape_y[b]));
              }
            }
          });
      }
      auto rho = Kokkos::create_mirror_view(charge);
      Kokkos::deep_copy(rho, charge);
      SumOverRanks(rho.data(), rho.size());
      for (auto pass { 0u };
           pass < params.template get<unsigned short>("algorithms.current_filters");
           ++pass) {
        for (auto j { 0 }; j < n_rows; ++j) {
          double before { 0.0 };
          for (auto k { 0 }; k < n_cols; ++k) {
            const auto here  = rho(k, j);
            const auto after = (k + 1 < n_cols) ? rho(k + 1, j) : 0.0;
            rho(k, j)        = 0.5 * here + 0.25 * (before + after);
            before           = here;
          }
        }
        for (auto k { 0 }; k < n_cols; ++k) {
          const auto start  = rho(k, 0);
          auto       before = rho(k, n_rows - 1);
          for (auto j { 0 }; j < n_rows; ++j) {
            const auto here  = rho(k, j);
            const auto after = (j + 1 < n_rows) ? rho(k, j + 1) : start;
            rho(k, j)        = 0.5 * here + 0.25 * (before + after);
            before           = here;
          }
        }
      }
      return rho;
    }

    // takes all particles of the region out and returns their charge at the nodes
    auto TakeOut(Domain<S, M>& domain) -> array_mirror_t<double**> {
      if constexpr (D == Dim::_2D) {
        const auto i_cut   = BoxCells() - reload_cells;
        const auto removed = ChargeAtNodes(domain, i_cut, BoxCells() + 1, 2u);
        const auto offset  = static_cast<int>(domain.offset_ncells()[0]);
        for (auto s { 0u }; s < 2u; ++s) {
          auto&      species = domain.species[s];
          const auto i1      = species.i1;
          auto       tag     = species.tag;
          npart_t    n_out { 0 };
          Kokkos::parallel_reduce(
            "TakeOut",
            species.rangeActiveParticles(),
            Lambda(prtlidx_t p, npart_t & n) {
              if (tag(p) == ParticleTag::alive and i1(p) + offset >= i_cut) {
                tag(p)  = ParticleTag::dead;
                n      += 1;
              }
            },
            n_out);
          reloaded[s] = n_out;
          if (n_out > 0) {
            species.RemoveDead(); // makes room for what is loaded next
          }
          NumberForGood(domain, s);
        }
        return removed;
      } else {
        (void)domain;
        return {};
      }
    }

    /*
      Particles that are followed (tracking) have a number of 32 bits, counted per
      rank. All plasma ever loaded in the region would use them up: 3.2e9 of 4.3e9 in
      30 / Omega_ci of shock_csheet_tilt30.toml. So the region only lends numbers:
      LendNumbers sets the count back after the load, and at the next shift
      NumberForGood gives those that have left the region in the meantime a number of
      their own.
    */
    void NumberForGood(Domain<S, M>& domain, unsigned int s) const {
      auto& species = domain.species[s];
      if (not species.use_tracking()) {
        return;
      }
      // the lent numbers of each rank, from its count on: a particle can have moved to
      // another rank since
      array_t<npart_t*> counts { "counts", metadomain.ndomains() };
      auto              counts_h = Kokkos::create_mirror_view(counts);
      counts_h(domain.index())   = species.counter();
      SumOverRanks(counts_h.data(), counts_h.size());
      Kokkos::deep_copy(counts, counts_h);
      const auto tag    = species.tag;
      auto       number = species.pld_i;
      const auto next   = species.counter();
      const auto here   = static_cast<npart_t>(domain.index());
      npart_t    n_new { 0 };
      Kokkos::parallel_scan(
        "NumberForGood",
        species.rangeActiveParticles(),
        Lambda(prtlidx_t p, npart_t & n, const bool last) {
#if defined(MPI_ENABLED)
          const auto owner = number(p, pldi::domIdx);
#else
          const auto owner = here;
#endif
          if (tag(p) == ParticleTag::alive and
              number(p, pldi::spcCtr) >= counts(owner)) {
            if (last) {
              number(p, pldi::spcCtr) = next + n;
#if defined(MPI_ENABLED)
              number(p, pldi::domIdx) = here;
#endif
            }
            n += 1;
          }
        },
        n_new);
      species.set_counter(next + n_new);
    }

    void LendNumbers(Domain<S, M>& domain, const npart_t (&before)[2]) const {
      for (auto s { 0u }; s < 2u; ++s) {
        auto& species = domain.species[s];
        raise::ErrorIf(species.use_tracking() and species.counter() < before[s],
                       fmt::format("shock_csheet: a rank has given all %u numbers "
                                   "that there are for particles followed by number",
                                   std::numeric_limits<npart_t>::max()),
                       HERE);
        species.set_counter(before[s]);
      }
    }

    /*
      Fields of the region after the load: those of the undisturbed upstream, but for
      E_x, which follows from the charge. It goes on from its value just ahead of the
      region, row by row, with the charge that the cut has left there, and would reach
      x_max and ring. So the new electrons are moved along x, by some hundredths of a
      cell, such that E_x ends at the edge of the region, within the width of a
      particle: the shorter this way, the less noise. Then E_x gets the field of all the
      charge that is there. div E = rho stays as good as it was.
      removed: charge at the nodes that TakeOut has taken away.
    */
    void SettleRegion(Domain<S, M>&                   domain,
                      const array_mirror_t<double**>& removed) const {
      if constexpr (D == Dim::_2D) {
        const auto ng     = static_cast<int>(N_GHOSTS);
        const auto reach  = ChargeReach();
        const auto i_cut  = BoxCells() - reload_cells;
        const auto n_cols = reload_cells + 2 * reach;
        const auto n_rows = static_cast<int>(domain.mesh.n_active(in::x2));
        const auto ni1    = static_cast<int>(domain.mesh.n_active(in::x1));
        // column of the arrays below = local column + shift
        const auto shift  = static_cast<int>(domain.offset_ncells()[0]) - i_cut + reach;
        // step of E_x [B0] at a node that holds a unit of charge
        const auto factor = static_cast<double>(
          params.template get<real_t>("scales.q0") /
          (params.template get<real_t>("scales.B0") *
           params.template get<real_t>("scales.V0")));
        auto       EM     = domain.fields.em;

        // E_x just ahead of the region, before the change
        array_t<double*> ex_ahead { "ex_ahead", static_cast<std::size_t>(n_rows) };
        const auto       i_ahead = reach - 1 - shift;
        if (i_ahead >= 0 and i_ahead < ni1) {
          Kokkos::parallel_for(
            "ExAhead",
            CreateRangePolicy<Dim::_1D>({ 0 }, { domain.mesh.n_active(in::x2) }),
            Lambda(cellidx_t j) { ex_ahead(j) = EM(i_ahead + ng, j + ng, em::ex1); });
        }
        auto ex_ahead_h = Kokkos::create_mirror_view(ex_ahead);
        Kokkos::deep_copy(ex_ahead_h, ex_ahead);
        SumOverRanks(ex_ahead_h.data(), ex_ahead_h.size());

        // move the electrons: by d cells makes E_x = factor * d * electrons per cell
        const auto stays     = ChargeAtNodes(domain, i_cut - reach, i_cut, 2u);
        const auto electrons = ChargeAtNodes(domain, i_cut, BoxCells() + 1, 1u);
        array_t<double**> move { "move_electrons", stays.extent(0), stays.extent(1) };
        auto              move_h = Kokkos::create_mirror_view(move);
        for (auto j { 0 }; j < n_rows; ++j) {
          auto ex = ex_ahead_h(j); // without the move, at x_max
          for (auto k { 0 }; k < n_cols; ++k) {
            ex += factor * (k < reach ? -removed(k, j) : stays(k, j));
          }
          // not at the first node: no electron may get out of the region
          for (auto k { 1 }; k < reload_cells; ++k) {
            const auto n         = std::max(-electrons(k + reach, j), 1.0);
            move_h(k + reach, j) = std::clamp(-ex / (factor * n), -0.5, 0.5);
          }
        }
        Kokkos::deep_copy(move, move_h);
        {
          auto&      species = domain.species[0];
          auto       i1      = species.i1;
          auto       dx1     = species.dx1;
          const auto i2      = species.i2;
          const auto dx2     = species.dx2;
          const auto tag     = species.tag;
          Kokkos::parallel_for(
            "MoveElectrons",
            species.rangeActiveParticles(),
            Lambda(prtlidx_t p) {
              const auto k = i1(p) + shift;
              if (tag(p) != ParticleTag::alive or k < reach) {
                return;
              }
              const auto fx = static_cast<double>(dx1(p));
              const auto fy = static_cast<double>(dx2(p));
              const auto j  = i2(p) % n_rows;
              const auto j_ = (j + 1) % n_rows;
              const auto d  = (1.0 - fx) * move(k, j) + fx * move(k + 1, j);
              const auto d_ = (1.0 - fx) * move(k, j_) + fx * move(k + 1, j_);
              const auto x  = static_cast<double>(i1(p)) + fx + (1.0 - fy) * d +
                             fy * d_;
              auto       i_new  = static_cast<int>(math::floor(x));
              auto       dx_new = static_cast<prtldx_t>(x - i_new);
              if (dx_new >= static_cast<prtldx_t>(1)) { // round-off
                i_new  += 1;
                dx_new  = static_cast<prtldx_t>(0);
              }
              if (i_new >= 0 and i_new < ni1) { // else it stays: not out of the rank
                i1(p)  = i_new;
                dx1(p) = dx_new;
              }
            });
        }

        // ahead of the region the change of E_x, in it the new value
        const auto loaded = ChargeAtNodes(domain, i_cut, BoxCells() + 1, 2u);
        array_t<double**> ex { "ex_of_region", stays.extent(0), stays.extent(1) };
        auto              ex_h = Kokkos::create_mirror_view(ex);
        for (auto j { 0 }; j < n_rows; ++j) {
          double sum { 0.0 };
          for (auto k { 0 }; k < n_cols; ++k) {
            sum += factor * (loaded(k, j) + (k < reach ? -removed(k, j) : stays(k, j)));
            ex_h(k, j) = sum + (k < reach ? 0.0 : ex_ahead_h(j));
          }
        }
        Kokkos::deep_copy(ex, ex_h);
        const auto flds   = init_flds;
        const auto metric = domain.mesh.metric;
        Kokkos::parallel_for(
          "FieldsOfRegion",
          CreateRangePolicy<Dim::_2D>(
            { 0, 0 },
            { domain.mesh.n_all(in::x1), domain.mesh.n_all(in::x2) }),
          Lambda(cellidx_t i1, cellidx_t i2) {
            const auto i = static_cast<int>(i1) - ng;
            const auto j = static_cast<int>(i2) - ng;
            const auto k = i + shift;
            if (k < 0 or k >= n_cols) {
              return;
            }
            const auto value = static_cast<real_t>(ex(k, (j + n_rows) % n_rows));
            if (k < reach) {
              EM(i1, i2, em::ex1) += value;
              return;
            }
            EM(i1, i2, em::ex1) = value;
            EM(i1, i2, em::ex2) = ZERO;
            EM(i1, i2, em::ex3) = ZERO;
            const auto i_ = static_cast<real_t>(i) + HALF;
            const auto j_ = static_cast<real_t>(j) + HALF;
            EM(i1, i2, em::bx3) = flds.bx3(
              { metric.template convert<1, Crd::Cd, Crd::Ph>(i_),
                metric.template convert<2, Crd::Cd, Crd::Ph>(j_) });
          });
      } else {
        (void)domain;
        (void)removed;
      }
    }

    // move the box ahead by window_shift cells
    void ShiftWindow(Domain<S, M>& domain) {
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

      array_mirror_t<double**> removed; // charge of what is taken out of the region
      if (reload_cells > 0) {
        removed = TakeOut(domain);
      }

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
      if (compensate_stopped_ions) {
        // the band need not be in the subdomain that gets the slab
        auto stopped_h = Kokkos::create_mirror_view(stopped_ions);
        Kokkos::deep_copy(stopped_h, stopped_ions);
        SumOverRanks(stopped_h.data(), stopped_h.size());
        ions_waiting = 0;
        for (auto j { 0u }; j < stopped_h.size(); ++j) {
          ions_waiting += static_cast<npart_t>(stopped_h(j));
          stopped_h(j)  = at_xmax ? stopped_h(j) : 0;
        }
        Kokkos::deep_copy(stopped_ions, stopped_h);
      }

      // new slab, or the whole reload region, of which several ranks can hold a
      // part: fresh plasma at rest. InjectUniform injects
      // floor(ppc * cells) particles, so a little slack keeps round-off in
      // the slab width from dropping one (of 192 per species and slab in
      // shock_csheet_window.toml: 0.5% too little plasma in every slab).
      // A workaround for entity's injector: drop it if that rounds instead.
      npart_t    n_pairs[2] = { 0, 0 }; // left out for stopped ions, and Harris pairs
      const auto x_max   = (reload_cells > 0) ? metadomain.mesh().extent(in::x1).second
                                              : x_edge;
      const auto load_dx = static_cast<real_t>(std::max(reload_cells, window_shift)) *
                           dx0;
      if (at_xmax or (reload_cells > 0 and x_edge > x_max - load_dx + HALF * dx0)) {
        real_t ncol = HALF * params.template get<real_t>("particles.ppc0");
        for (auto d { 1u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          ncol *= static_cast<real_t>(domain.mesh.n_active(static_cast<in>(d)));
        }
        const auto slack = std::min(static_cast<real_t>(0.01), HALF / ncol);
        boundaries_t<real_t> slab;
        for (auto d { 0u }; d < static_cast<unsigned int>(M::Dim); ++d) {
          if (d == 0) {
            slab.emplace_back(x_max - load_dx - slack * dx0, x_max);
          } else {
            slab.push_back(Range::All);
          }
        }
        const npart_t n_old[2] = { domain.species[0].npart(),
                                   domain.species[1].npart() };
        const npart_t numbers[2] = { domain.species[0].counter(),
                                     domain.species[1].counter() };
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
        slab[0].first = x_max - load_dx + HALF * dx0;
        n_pairs[1]    = InjectHarris(domain, slab);
        if (reload_cells > 0 or
            (metadomain.ndomains() > 1 and
             params.template get<bool>("simulation.domain.load_balance.enable"))) {
          KeepInside(domain, n_old);
        }
        // the injectors keep the labels of the slots they reuse
        for (auto s { 0u }; s < 2u; ++s) {
          auto& species = domain.species[s];
          if (species.npld_r() > 0) {
            auto label = species.pld_r;
            Kokkos::parallel_for(
              "ClearLabels",
              CreateParticleRangePolicy<Dim::_1D>({ n_old[s] }, { species.npart() }),
              Lambda(prtlidx_t p) { label(p, 0) = ZERO; });
          }
        }
        if (compensate_stopped_ions) {
          n_pairs[0] = LeaveOutPairs(domain, n_old);
        }
        if (reload_cells > 0) {
          reloaded[2] = domain.species[0].npart() - n_old[0] - n_pairs[1];
          reloaded[3] = n_pairs[1];
          LendNumbers(domain, numbers);
        }
      }
      if (reload_cells > 0) {
        SettleRegion(domain, removed);
        metadomain.CommunicateFields(domain, Comm::E | Comm::B);
        SumOverRanks(reloaded, 4);
      }
      SumOverRanks(n_pairs, 2);
      ions_waiting   -= n_pairs[0];
      pairs_left_out += n_pairs[0];
      harris_pairs   += n_pairs[1];
    }

    void CustomPostStep(timestep_t, simtime_t time, Domain<S, M>& domain) {
      DampTransverseMeanE(domain);
      if (not moving_window) {
        return;
      }
      const auto first_step = (count_start < 0.0);
      if (first_step) {
        count_start = time;
        if (params.template get<bool>("checkpoint.is_resuming")) {
          // a checkpoint of a run with load balancing makes entity build new domains,
          // which start from its own seed
          SeedDomains();
        }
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
      const auto time_end   = time + static_cast<simtime_t>(dt);
      const auto shift      = WindowCells(time_end) - WindowCells(time);
      const auto n_left_out = pairs_left_out;
      const auto n_harris   = harris_pairs;
      std::fill_n(reloaded, 4, 0);
      if (shift > 0) {
        raise::ErrorIf(shift != window_shift,
                       "shock_csheet: piston moved more than one window shift "
                       "in a single step",
                       HERE);
        ShiftWindow(domain);
      }
      // these lines allow an exact check of the particle number; those of the
      // first step tell from when on they count
      const auto some_stopped = shift > 0 and
                                (pairs_left_out > n_left_out or ions_waiting > 0);
      if (compensate_stopped_ions and (first_step or some_stopped)) {
        info::Print(fmt::format("stopped ions at t = %.2f: %u pairs left out at "
                                "x_max (%u since t = %.2f), %u still to come",
                                time_end,
                                pairs_left_out - n_left_out,
                                pairs_left_out,
                                count_start,
                                ions_waiting));
      }
      if (reload_cells > 0) {
        if (first_step or shift > 0) {
          info::Print(fmt::format("reload region at t = %.2f: %u electrons and %u "
                                  "ions taken out at x_max, %u background and %u "
                                  "Harris pairs loaded (this run: from t = %.2f on)",
                                  time_end,
                                  reloaded[0],
                                  reloaded[1],
                                  reloaded[2],
                                  reloaded[3],
                                  count_start));
        }
      } else if (csheet != CSheet::none and
                 (first_step or harris_pairs > n_harris)) {
        info::Print(fmt::format("Harris pairs at t = %.2f: %u came in at x_max "
                                "(%u since t = %.2f)",
                                time_end,
                                harris_pairs - n_harris,
                                harris_pairs,
                                count_start));
      }
    }
  };
} // namespace user

#endif
