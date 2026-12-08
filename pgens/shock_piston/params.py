#!/usr/bin/env python3
"""
Parameter calculator for the `shock_piston` problem generator.

Takes the physical (dimensionless) parameters of the shock and prints the
corresponding entity input values, plus derived scales and resolution checks.

Code units used by shock_piston.toml:
  length = d_e (electron skin depth), time = 1 / omega_pe, c = 1,
  B in units of B0 (Bmag = 1 is the upstream field).

entity conventions this relies on:
  * ppc0 counts all species together; with n_e = n_i = n0 / 2 the electron
    skin depth is d_e = sqrt(2) * skindepth0.
  * larmor0 is the Larmor radius of a u = 1 particle in B0, i.e. c / Omega_ce.
  * temperatures are kT / (m_e c^2), so kT_e / (m_e c^2) = (v_th,e / c)^2 with
    v_th = sqrt(kT / m).

Example (defaults reproduce shock_piston.toml):
  python params.py
  python params.py --mime 100 --wpe-wce 8 --MA 6 --theta 75 --dim 2 --Ly 20
  python params.py --window                # box that moves with the piston

With --window the box only has to hold the downstream, which grows as
(v_shock - v_piston) t = v_piston t / (r - 1), plus an upstream buffer (--buffer)
in front of the shock; --Lx then defaults to that length.
"""

import argparse
import math


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mime", type=float, default=25.0, help="m_i / m_e")
    p.add_argument("--beta-i", type=float, default=1.0, help="ion plasma beta")
    p.add_argument("--TiTe", type=float, default=1.0, help="T_i / T_e")
    p.add_argument("--MA", type=float, default=4.5,
                   help="v_piston / v_A,i (= inflow Alfven Mach number of the wall setup)")
    p.add_argument("--wpe-wce", type=float, default=10.0,
                   help="omega_pe / Omega_ce (sets v_A / c; physical solar wind is ~100-1000)")
    p.add_argument("--theta", type=float, default=90.0, help="theta_Bn [deg]")
    p.add_argument("--cells-per-de", type=float, default=10.0, help="resolution")
    p.add_argument("--cfl", type=float, default=0.45)
    p.add_argument("--dim", type=int, default=1, choices=[1, 2, 3])
    p.add_argument("--Lx", type=float, default=None,
                   help="box length [d_i] (default: 200, or downstream + buffer with --window)")
    p.add_argument("--Ly", type=float, default=10.0, help="transverse size for 2D/3D [d_i]")
    p.add_argument("--tmax", type=float, default=20.0, help="runtime [1/Omega_ci]")
    p.add_argument("--ppc0", type=float, default=128.0, help="particles per cell, both species")
    p.add_argument("--window", action="store_true",
                   help="moving window that follows the piston (setup.moving_window)")
    p.add_argument("--buffer", type=float, default=20.0,
                   help="--window: upstream length kept ahead of the shock, incl. the "
                        "MATCH layer [d_i]")
    p.add_argument("--r", type=float, default=2.5,
                   help="compression ratio assumed for the shock-speed estimate "
                        "(1D test at M_A=4.5, theta=90: r ~ 2.9)")
    a = p.parse_args()

    # --- plasma scales (units: d_e = 1, omega_pe = 1, c = 1) ---------------
    de = 1.0
    di = math.sqrt(a.mime) * de
    vAe = 1.0 / a.wpe_wce                 # electron Alfven speed = Omega_ce / omega_pe
    vAi = vAe / math.sqrt(a.mime)
    beta_e = a.beta_i / a.TiTe
    vth_i = math.sqrt(a.beta_i / 2.0) * vAi
    vth_e = math.sqrt(beta_e / 2.0) * vAe
    kTe = vth_e**2                        # kT_e / (m_e c^2)
    v_piston = a.MA * vAi
    Wce = vAe                             # Omega_ce / omega_pe
    Wci = Wce / a.mime
    lambdaD = vth_e
    rLi = vth_i / Wci
    rLe = vth_e / Wce

    # --- grid --------------------------------------------------------------
    dx = de / a.cells_per_de
    dt = a.cfl * dx / math.sqrt(a.dim)
    tmax = a.tmax / Wci
    nsteps = tmax / dt
    # shock speed from mass conservation: v_shock = v_piston * r / (r - 1)
    v_shock = v_piston * a.r / (a.r - 1.0)
    L_down = (v_shock - v_piston) * tmax  # downstream length at tmax [d_e]
    if a.Lx is None:
        a.Lx = math.ceil(L_down / di + a.buffer) if a.window else 200.0
    Lx = a.Lx * di
    Ly = a.Ly * di
    nx = round(Lx / dx)
    ny = round(Ly / dx)

    print("# ---- physical parameters ----")
    print(f"# v_A,i / c       = {vAi:.4g}")
    print(f"# v_piston / c    = {v_piston:.4g}")
    print(f"# v_th,e / c      = {vth_e:.4g}    v_th,i / c = {vth_i:.4g}")
    print(f"# beta_e          = {beta_e:.4g}    beta_i = {a.beta_i:.4g}")
    print(f"# d_i             = {di:.4g} d_e")
    print(f"# r_L,i (thermal) = {rLi:.4g} d_e    r_L,e = {rLe:.4g} d_e")
    print(f"# 1/Omega_ci      = {1/Wci:.4g} / omega_pe")
    print(f"# Debye length    = {lambdaD:.4g} d_e = {lambdaD/dx:.3g} dx")
    if lambdaD / dx < 0.5:
        print("#   WARNING: Debye length under-resolved (< 0.5 dx): expect "
              "numerical heating; raise --cells-per-de or lower --wpe-wce")
    if v_piston > 0.3:
        print("#   WARNING: v_piston > 0.3 c, shock becomes mildly relativistic")
    print(f"# dt              = {dt:.4g} / omega_pe")
    print(f"# steps           = {nsteps:.4g}")
    ncells_t = (ny if a.dim >= 2 else 1) * (ny if a.dim == 3 else 1)  # transverse
    if a.window:
        print(f"# moving window: downstream at tmax ~ {L_down:.4g} d_e = {L_down / di:.3g} d_i "
              f"for r = {a.r}; box {Lx:.4g} d_e = {a.Lx:.4g} d_i")
        print(f"#   upstream ahead of the shock at tmax ~ {(Lx - L_down) / di:.3g} d_i")
        if Lx - L_down < 0.5 * a.buffer * di:
            print("#   WARNING: the shock gets close to x_max, enlarge --Lx or --buffer")
        n_end = a.ppc0 * ncells_t * ((nx - L_down / dx) + a.r * L_down / dx)
        print(f"# particles       = {a.ppc0 * nx * ncells_t:.4g} at t = 0, "
              f"~{n_end:.4g} at tmax (downstream compressed by r)")
    else:
        print(f"# shock position at tmax ~ {v_shock * tmax:.4g} d_e for r = {a.r} "
              f"(box: {Lx:.4g} d_e)")
        if v_shock * tmax > 0.9 * Lx:
            print("#   WARNING: shock may reach the x_max boundary, enlarge --Lx")
        print(f"# particles       = {a.ppc0 * nx * ncells_t:.4g} total")
    print()

    print("[simulation]")
    print(f"  runtime = {tmax:.6g}")
    print("[grid]")
    if a.dim == 1:
        print(f"  resolution = [{nx}]")
        print(f"  extent     = [[0.0, {Lx:.6g}]]")
    elif a.dim == 2:
        print(f"  resolution = [{nx}, {ny}]")
        print(f"  extent     = [[0.0, {Lx:.6g}], [{-Ly/2:.6g}, {Ly/2:.6g}]]")
    else:
        print(f"  resolution = [{nx}, {ny}, {ny}]")
        print(f"  extent     = [[0.0, {Lx:.6g}], [{-Ly/2:.6g}, {Ly/2:.6g}], "
              f"[{-Ly/2:.6g}, {Ly/2:.6g}]]")
    print("[scales]")
    print(f"  skindepth0 = {de / math.sqrt(2.0):.8g}")
    print(f"  larmor0    = {1.0 / Wce:.8g}")
    print("[algorithms.timestep]")
    print(f"  CFL = {a.cfl}")
    print("[particles]")
    print(f"  ppc0 = {a.ppc0}")
    print(f"  # ion species: mass = {a.mime}")
    print("[setup]")
    print(f"  piston_velocity   = {v_piston:.6g}")
    print(f"  temperature       = {kTe:.6g}")
    print(f"  temperature_ratio = {a.TiTe}")
    print("  Bmag              = 1.0")
    print(f"  Btheta            = {a.theta}")
    if a.window:
        print("  moving_window     = true")


if __name__ == "__main__":
    main()
