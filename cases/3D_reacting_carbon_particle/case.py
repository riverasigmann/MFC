#!/usr/bin/env python3
"""
Single reacting carbon sphere in hot crossflow (current master): validation against the trends of Kestel (2016 thesis, Ch. 3).

A fixed 200 um carbon sphere (Kestel's size) sits in hot moist air at --T_inf and --Re (inflow properties). The surface
temperature comes from the reacting-surface energy balance (thermal_bc = 2: gas conduction against the heat of the surface
reactions, no radiation, no solid heat capacity), so quasi-steady is a few flow-through times, not a solid heat-up.
--thermal_bc 1 holds the wall at --Twall instead (numerical baseline). Without radiation the surface temperature differs from
Kestel's, and thermal_bc = 2 takes the low (kinetic) root while one exists, so a cool T_inf may never ignite.

Gas-phase chemistry is the reduced 11-species GRI mechanism and the surface chemistry the porous-graphite (Bradley/Chelliah)
mechanism, copies of those in examples/2D_ibm_reacting_surface kept in cases/. ib_wall_order = 2 is the velocity fill only; the wall heat and species
fluxes stay first order.

    ./mfc.sh run cases/3D_reacting_carbon_particle/smoke_test/case.py -t pre_process simulation -c tuo -n 1 --gpu mp   # smoke test
    ./mfc.sh run cases/3D_reacting_carbon_particle/case.py -t pre_process simulation -c tuo -n 1 --gpu mp -- --thermal_bc 1
    ./mfc.sh run cases/3D_reacting_carbon_particle/case.py -t pre_process simulation -c tuo -n 4 --gpu mp -- --cells_per_D 24

Run each T_inf / Re / resolution in its own copy of this directory, since the output goes next to case.py. Outputs:
D/ib_heat.dat column 3 = surface gasification rate [kg/s] (divide by pi D^2 for the mean m''); column 6 is
Twall, 0 for thermal_bc = 2, whose wall temperature is per point in
D/ib_surface_<rank>_<save>.dat: x y z ib nx ny nz area T_wall mdot per surface point (local flux around the sphere). The end of
the run prints how many surface solves did not converge (fell back to an inert wall) and the [WALLFILL] tier shares.
"""

import argparse
import json
import math
import os
import sys

import cantera as ct

HERE = os.path.dirname(os.path.abspath(__file__))
MECH_DIR = os.path.normpath(os.path.join(HERE, ".."))  # cases/, shared by the cases
GAS = os.path.join(MECH_DIR, "carbon_gasphase_reduced_gri11.yaml")
SURF = os.path.join(MECH_DIR, "carbon_surface_bradley_11species.yaml")
AIR = {"N2": 0.760557, "O2": 0.233, "H2O": 0.0058, "CO2": 0.000643}

parser = argparse.ArgumentParser(prog="3D_reacting_carbon_particle")
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC toolchain state.")
parser.add_argument("--D", type=float, default=200e-6, help="Particle diameter [m].")
parser.add_argument("--Re", type=float, default=50.0, help="Reynolds number with inflow properties at T_inf.")
parser.add_argument("--T_inf", type=float, default=1600.0, help="Free-stream temperature [K].")
parser.add_argument("--p_inf", type=float, default=101325.0, help="Pressure [Pa].")
parser.add_argument("--thermal_bc", type=int, default=2, choices=(1, 2), help="2: surface energy balance, 1: wall held at --Twall.")
parser.add_argument("--Twall", type=float, default=None, help="Wall temperature for --thermal_bc 1 [K] (default T_inf).")
parser.add_argument("--cells_per_D", type=int, default=12, help="Cells across the diameter (12 smoke test, 24+ for results).")
parser.add_argument("--xu", type=float, default=5.0, help="Upstream extent [D].")
parser.add_argument("--xd", type=float, default=15.0, help="Downstream extent [D].")
parser.add_argument("--hy", type=float, default=5.0, help="Lateral half width in y and z [D]; area blockage pi/(16 hy^2).")
parser.add_argument("--tstar", type=float, default=60.0, help="Run length t U / D (extend until ib_heat.dat is flat).")
parser.add_argument("--frames", type=int, default=60, help="Number of saves.")
parser.add_argument("--cfl", type=float, default=0.5, help="Target CFL of the adaptive step (RK3 is stable to about 0.63).")
parser.add_argument("--stride", type=int, default=10, help="Steps between ib_forces.dat / ib_heat.dat rows.")
parser.add_argument("--set", action="append", default=[], metavar="KEY=VAL", help="Override a case parameter.")
args, _ = parser.parse_known_args()

D, R = args.D, 0.5 * args.D
gas = ct.Solution(GAS)
gas.TPY = args.T_inf, args.p_inf, AIR
rho_inf, mu_inf, a_inf = gas.density, gas.viscosity, gas.sound_speed
Y_inf = gas.Y.copy()
u_inf = args.Re * mu_inf / (rho_inf * D)

dx = D / args.cells_per_D
Lx, Ly = (args.xu + args.xd) * D, 2.0 * args.hy * D
Nx, Ny = round(Lx / dx), round(Ly / dx)
t_stop = args.tstar * D / u_inf

case = {
    "run_time_info": "T",
    # Domain: sphere at the origin
    "x_domain%beg": -args.xu * D,
    "x_domain%end": args.xd * D,
    "y_domain%beg": -args.hy * D,
    "y_domain%end": args.hy * D,
    "z_domain%beg": -args.hy * D,
    "z_domain%end": args.hy * D,
    "m": Nx - 1,
    "n": Ny - 1,
    "p": Ny - 1,
    "cyl_coord": "F",
    # Time: adaptive step to t U / D = tstar
    "cfl_adap_dt": "T",
    "cfl_target": args.cfl,
    "n_start": 0,
    "t_save": t_stop / args.frames,
    "t_stop": t_stop,
    # Numerics, as examples/nD_ibm_carbon_burn (HLLC and model_eqns = 2 are required by ib_flux_wall)
    "num_patches": 1,
    "num_fluids": 1,
    "model_eqns": 2,
    "alt_soundspeed": "F",
    "mpp_lim": "F",
    "mixture_err": "T",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "weno_Re_flux": "T",
    "weno_avg": "T",
    "avg_state": 2,
    "mapped_weno": "T",
    "null_weights": "F",
    "mp_weno": "F",
    "riemann_solver": 2,
    "wave_speeds": 1,
    "low_Mach": 0,
    "viscous": "T",
    "fd_order": 4,
    # Characteristic subsonic inflow, outflow holding p_inf, periodic sides (a 2 hy D square array of spheres)
    "bc_x%beg": -7,
    "bc_x%grcbc_in": "T",
    "bc_x%vel_in(1)": u_inf,
    "bc_x%vel_in(2)": 0.0,
    "bc_x%vel_in(3)": 0.0,
    "bc_x%pres_in": args.p_inf,
    "bc_x%alpha_rho_in(1)": rho_inf,
    "bc_x%alpha_in(1)": 1.0,
    "bc_x%end": -8,
    "bc_x%grcbc_out": "T",
    "bc_x%pres_out": args.p_inf,
    "bc_y%beg": -1,
    "bc_y%end": -1,
    "bc_z%beg": -1,
    "bc_z%end": -1,
    # Chemistry and transport
    "chemistry": "T",
    "chem_params%diffusion": "T",
    "chem_params%reactions": "T",
    "chem_params%transport_model": 1,
    "chem_params%reaction_substeps": 2,
    "chem_params%adap_substeps": "T",
    "chem_params%reaction_substeps_max": 16,
    "chem_params%transport_dt": "T",
    "cantera_file": GAS,
    "surface_cantera_file": SURF,
    "surface_phase": "carbon_surface",
    "chem_wrt_T": "T",
    # Free stream
    "patch_icpp(1)%geometry": 9,
    "patch_icpp(1)%x_centroid": 0.5 * (args.xd - args.xu) * D,
    "patch_icpp(1)%y_centroid": 0.0,
    "patch_icpp(1)%z_centroid": 0.0,
    "patch_icpp(1)%length_x": Lx,
    "patch_icpp(1)%length_y": Ly,
    "patch_icpp(1)%length_z": Ly,
    "patch_icpp(1)%vel(1)": u_inf,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%vel(3)": 0.0,
    "patch_icpp(1)%pres": args.p_inf,
    "patch_icpp(1)%alpha_rho(1)": rho_inf,
    "patch_icpp(1)%alpha(1)": 1.0,
    # Reacting carbon sphere, off the grid symmetry planes by fractions of dx
    "ib": "T",
    "num_ibs": 1,
    "patch_ib(1)%geometry": 8,
    "patch_ib(1)%x_centroid": dx / 3.0,
    "patch_ib(1)%y_centroid": dx / 5.0,
    "patch_ib(1)%z_centroid": dx / 7.0,
    "patch_ib(1)%radius": R,
    "patch_ib(1)%slip": "F",
    "patch_ib(1)%thermal_bc": args.thermal_bc,
    "patch_ib(1)%surface_reaction": 1,
    # Wall treatment (the master defaults, set explicitly)
    "ib_flux_wall": "T",
    "ib_ip_interp": 2,
    "ib_wall_order": 2,  # quadratic fill for velocity only; wall heat and species fluxes stay first order
    "ib_visc_compact": "T",
    "ib_second_order_vel": "F",  # replaced by ib_wall_order = 2 (the two are refused together)
    # Fluid properties
    "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
    "fluid_pp(1)%eos": "stiffened_gas",
    "fluid_pp(1)%pi_inf": 0.0,
    "fluid_pp(1)%Re(1)": 1.0 / mu_inf,
    # Output
    "parallel_io": "T" if args.mfc.get("mpi", True) else "F",
    "format": "silo",
    "precision": "single",
    "prim_vars_wrt": "T",
    "ib_state_wrt": "T",
    "ib_force_wrt": "T",
    "ib_heat_wrt": "T",
    "ib_surface_wrt": "T",
    "ib_force_stride": args.stride,
}
if args.thermal_bc == 1:
    case["patch_ib(1)%Twall"] = args.T_inf if args.Twall is None else args.Twall
for i, y in enumerate(Y_inf):
    case[f"patch_icpp(1)%Y({i + 1})"] = float(y)
    case[f"chem_wrt_Y({i + 1})"] = "T"
for kv in args.set:
    k, v = kv.split("=", 1)
    try:
        case[k] = json.loads(v)
    except json.JSONDecodeError:
        case[k] = v

if __name__ == "__main__":
    dt_est = args.cfl * dx / (u_inf + a_inf)
    print(
        f"Re_D {args.Re:.0f}  T_inf {args.T_inf:.0f} K  u_inf {u_inf:.2f} m/s  Mach {u_inf / a_inf:.4f}  thermal_bc {args.thermal_bc}  "
        f"grid {Nx} x {Ny} x {Ny} = {Nx * Ny * Ny / 1e6:.1f} M cells  dx = {dx * 1e6:.1f} um  "
        f"blockage {math.pi / (16.0 * args.hy**2):.4f}  D/u = {D / u_inf:.3e} s  t_stop = {t_stop:.4e} s  "
        f"~{D / u_inf / dt_est:.0f} acoustic steps per D/u, ~{t_stop / dt_est:.0f} total",
        file=sys.stderr,
    )
    print(json.dumps(case))
