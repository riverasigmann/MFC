#!/usr/bin/env python3
"""
3-D stationary spherical carbon particle: Kestel benchmark.
GPU SCALING / TIMING CASE: Tier 1 T2000 (d = 200 um, Re = 10, dry air), restarted from a mid-run save
of the finished kestel_tier1/T2000 run and advanced t* = 0.15 (~280 steps), past the start-up transient.
Physics, grid and IB/chemistry settings are identical to kestel_tier1/T2000.
submit_scaling.sh links that save into ./restart_data as save index 1 (read-only); this run writes index 2.
Compare carbon flux with Kestel thesis Table 3.3 (0.141 / 0.227 / 0.272 kg m^-2 s^-1 at 1500 / 2000 / 2500 K).
Development configuration; outer BCs and convergence require verification.
Required mechanism files:
    carbon_gasphase_reduced_gri11.yaml
    carbon_surface_bradley_11species.yaml
"""

import json
import os
import sys
import math
import struct

import cantera as ct

#
# USER PARAMETERS
#
# ============================================================
# 1. USER PARAMETERS
# ============================================================

# Chemistry mechanisms
current_dir = os.path.dirname(os.path.abspath(__file__))
ctfile = os.path.join(current_dir, "carbon_gasphase_reduced_gri11.yaml")
surface_ctfile = os.path.join(current_dir, "carbon_surface_bradley_11species.yaml")

# Read in pack
# Read in particle pack
pack_file = os.path.join(current_dir, "points.in")

if not os.path.exists(pack_file):
    raise FileNotFoundError(
        f"Missing IBM pack file: {pack_file}\n"
        "Supply points.in with one row: 0 0 0 0.002"
    )


def read_particle_pack(filename):
    particles = []

    with open(filename, "r") as f:
        for line in f:
            s = line.strip()

            # Skip blank lines and header/comments
            if not s or s.startswith("#"):
                continue

            cols = s.split()

            if len(cols) != 4:
                raise RuntimeError(
                    f"Expected x, y, z, D in {filename}, got:\n{s}"
                )

            x = float(cols[0])
            y = float(cols[1])
            z = float(cols[2])
            D = float(cols[3])

            particles.append((x, y, z, D))

    if not particles:
        raise RuntimeError(f"No particles found in {filename}")

    return particles


particles = read_particle_pack(pack_file)
N_particles = len(particles)
if N_particles != 1:
    raise ValueError("Expected exactly one sphere")


# Reference/leading particle: leftmost particle in the generated pack.
lead_index = min(
    range(N_particles),
    key=lambda i: particles[i][0],
)


# Reacting immersed-boundary surface
# thermal_bc: 0 = zero normal temperature gradient
#             1 = prescribed surface temperature
#             2 = coupled surface energy balance
#             3 = lumped particle thermal storage
thermal_bc = 2
surface_reaction = 1  # 0 = disabled; 1 = enabled

# Solid thermal properties
cp_solid = 1800.0      # J/(kg K)
emissivity = 1.0
heat_power = 0.0      # W in 3D
thermal_layer = 0.1 * particles[0][3]   # m

# Freestream conditions
p_inf = 101325.0  # Pa
T_inf = 2000.0  # K
T_rad = T_inf
Re_target = 10.0  # Tier 1: Kestel Table 3.3

# Freestream mass fractions
Y_inf = {
    "N2": 0.767,  # Kestel dry air, Table 3.7
    "O2": 0.232,
    "H2O": 0.001,
    "CO2": 0.0,
}

# Prescribed wall temperature for thermal_bc = 1
# Initial wall temperature for thermal_bc = 3
# Initial gas-layer reference for thermal_bc = 2
Twall = 2100.0  # K  (initial gas-layer reference only for thermal_bc=2)

# Sphere and domain geometry
D = particles[0][3]  # sphere diameter from points.in (m)
Lx = 15.0 * D
Ly = 12.0 * D
Lz = 12.0 * D
Lx0, Lx1 = -5.0*D, 10.0*D
Ly0, Ly1 = -Ly/2, Ly/2
Lz0, Lz1 = -Lz/2, Lz/2
if any(abs(v) > 1e-12 for v in particles[0][:3]):
    raise ValueError("points.in must specify a centered sphere")

# Grid and simulation duration
cells_per_D = 20
cfl = 0.5

# Convective nondimensional time: Tstar = t * u_inf / D
# Timing window after the restart: t* = 0.15 is about 280 steps at 2000 K (~1850 steps per t*).
# A fresh start (no linked save, the fresh_* runs) times t* 0 to 0.2 (~370 steps), the start-up transient.
# Override either window, e.g. SCALING_TSTAR=0.1 or SCALING_FRESH_TSTAR=0.1
ib_state_file = os.path.join(current_dir, "restart_data", "ib_state_1.dat")
restart = os.path.exists(ib_state_file)
if restart:
    Tstar = float(os.environ.get("SCALING_TSTAR", "0.15"))
else:
    Tstar = float(os.environ.get("SCALING_FRESH_TSTAR", "0.2"))
total_frames = 1

# Chemistry and transport
chemistry = "T"
diffusion = "T"
reactions = "T"
transport_model = 1
transport_dt = "T"
substeps = 2
adap = "F"
substeps_max = 8

# Numerics
low_Mach = 2
fd_order = 4

# Surface blowing / injection
v_blow = 0.0
inj_species = 0

# IBM motion
moving_ibm = 0
rho_particle = 1800.0  # kg/m^3
particle_mass = rho_particle * math.pi * D**3 / 6.0  # kg, sphere


#
# FREESTREAM AND FILM PROPERTIES
#

gas = ct.Solution(ctfile)

# Freestream properties
gas.TPY = T_inf, p_inf, Y_inf
Y_inf_vec = gas.Y.copy()
a_inf = gas.sound_speed
rho_inf = gas.density
mu_inf = gas.viscosity
alpha_inf = gas.thermal_conductivity / (rho_inf * gas.cp_mass)
u_inf = Re_target * mu_inf / (rho_inf * D)
Mach_inf = u_inf / a_inf
Re_D_inf = rho_inf * u_inf * D / mu_inf

# Film properties evaluated at T_film = (T_inf + Twall)/2
T_film = 0.5 * (T_inf + Twall)
gas.TPY = T_film, p_inf, Y_inf
rho_film = gas.density
mu_film = gas.viscosity
Re_D_film = rho_film * u_inf * D / mu_film


# Verify the prescribed dimensionless parameters
Re_check = rho_inf * u_inf * D / mu_inf
Mach_check = u_inf / a_inf


#
# GRID
#

dx = D / cells_per_D
dy = dx
dz = dx
Nx = int(round(Lx / dx))
Ny = int(round(Ly / dy))
Nz = int(round(Lz / dz))
p = Nz - 1
m = Nx - 1
n = Ny - 1

# Preserve centered sphere geometry
yshift = 0.0

# Nudge the sphere off the grid symmetry planes by fractions of a cell, as in the res runs.
# points.in stays at the origin; the offset is added to the IB centroid only.
x_off, y_off, z_off = dx / 3.0, dx / 5.0, dx / 7.0

#
# TIME INTEGRATION
#

# dt and NT provide diagnostic estimates only; MFC uses CFL-based
# adaptive time stepping for the actual simulation.
dt = cfl * dx / (u_inf + a_inf)
NT = int(Tstar * D / u_inf / dt)

# Restart: the linked save is index 1. MFC resumes at the time stored in ib_state_1.dat (first real),
# not at t_save*n_start. Choosing t_save just under t_stop/2 keeps int(t_restart/t_save) = 1 (no save
# during the window) and makes the single final save index 2, so the linked index-1 files are never written.
if restart:
    with open(ib_state_file, "rb") as f:
        t_restart = struct.unpack("d", f.read(8))[0]
    Tend = t_restart + Tstar * D / u_inf
    t_save = 0.499999 * Tend
    if not (1.0 <= t_restart / t_save < 2.0):
        raise ValueError(f"restart time {t_restart:.4e} s too early for a t* = {Tstar} window; use a later save")
else:  # fresh start from t = 0 (pre_process runs); one save at the end
    t_restart = 0.0
    Tend = Tstar * D / u_inf
    t_save = Tend

#
# DIAGNOSTICS
#

print(
    f"""Reacting carbon-particle example
--------------------------------
Gas mechanism       = {os.path.basename(ctfile)}
Surface mechanism   = {os.path.basename(surface_ctfile)}
Freestream           = {Y_inf}
Pressure             = {p_inf:.1f} Pa
Freestream T         = {T_inf:.1f} K
Film T               = {T_film:.1f} K
Mach number          = {Mach_inf:.4f}
Freestream velocity  = {u_inf:.4f} m/s
Re_D (freestream)    = {Re_D_inf:.1f}
Re_D (film)          = {Re_D_film:.1f}
Initial reference T  = {Twall:.1f} K
Particle diameter    = {D:.4e} m
Cells across D       = {cells_per_D}
Grid                 = {Nx} x {Ny} x {Nz}
Domain in x          = [{Lx0:.4f}, {Lx1:.4f}] m
Domain in y          = [{Ly0:.4f}, {Ly1:.4f}] m
Domain in z          = [{Lz0:.4f}, {Lz1:.4f}] m
Total grid pts       = {Nx*Ny*Nz}
Thermal diffusivity  = {alpha_inf:.6e} m^2/s
Restart time         = {t_restart:.6e} s (t* = {t_restart*u_inf/D:.2f})
Final time           = {Tend:.6e} s
Grid size            = {dx:.6e}, {dy:.6e}, {dz:.6e} m
Grid indices (m,n,p) = {m}, {n}, {p}
Tstar                = {Tstar:.2f}
Estimated time steps = {NT}
dt                   = {dt}
""",
    file=sys.stderr,
)

#
# MFC CASE
#

case = {
    "run_time_info": "T",

    # Domain
    "x_domain%beg": Lx0,
    "x_domain%end": Lx1,
    "y_domain%beg": Ly0,
    "y_domain%end": Ly1,
    "m": m,
    "n": n,
    "z_domain%beg": Lz0,
    "z_domain%end": Lz1,
    "p": p,
    "cyl_coord": "F",

    # Time integration
    "cfl_adap_dt": "T",
    "cfl_target": cfl,
    "n_start": 1 if restart else 0,  # 1 = restart from the linked save
    "t_save": t_save,
    "t_stop": Tend,
    "t_step_print": 1,

    # Numerics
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
    "low_Mach": low_Mach,
    "wave_speeds": 1,
    "viscous": "T",
    "fd_order": fd_order,

    # Characteristic inflow and pressure-relaxing open boundaries.
    # Verify ambient T/species and backflow behavior before production.
    "ib_mass_relax": 0,
    "bc_x%beg": -7,
    "bc_x%end": -8,
    "bc_x%pres_out": p_inf,
    "bc_x%grcbc_vel_out": "F",
    "bc_x%grcbc_out": "T",
    "bc_y%beg": -8,
    "bc_y%end": -8,
    "bc_y%pres_out": p_inf,
    "bc_y%grcbc_vel_out": "F",
    "bc_y%grcbc_out": "T",
    "bc_z%beg": -8,
    "bc_z%end": -8,
    "bc_z%pres_out": p_inf,
    "bc_z%grcbc_vel_out": "F",
    "bc_z%grcbc_out": "T",

    # Prescribed characteristic inflow state
    "bc_x%grcbc_in": "T",
    "bc_x%vel_in(1)": u_inf,
    "bc_x%vel_in(2)": 0.0,
    "bc_x%vel_in(3)": 0.0,
    "bc_x%pres_in": p_inf,
    "bc_x%alpha_rho_in(1)": rho_inf,
    "bc_x%alpha_in(1)": 1.0,

    # Chemistry and transport
    "chemistry": chemistry,
    "chem_params%diffusion": diffusion,
    "chem_params%reactions": reactions,
    "chem_params%transport_model": transport_model,
    "chem_params%transport_dt": transport_dt,
    "chem_params%reaction_substeps": substeps,
    "chem_params%adap_substeps": adap,
    "chem_params%reaction_substeps_max": substeps_max,
    "cantera_file": ctfile,
    "surface_cantera_file": surface_ctfile,
    "surface_phase": "carbon_surface",
    "chem_wrt_T": "T",

    # Initial freestream
    "patch_icpp(1)%geometry": 9,
    "patch_icpp(1)%x_centroid": 0.5 * (Lx0 + Lx1),
    "patch_icpp(1)%y_centroid": 0.5 * (Ly0 + Ly1),
    "patch_icpp(1)%length_x": Lx,
    "patch_icpp(1)%length_y": Ly,
    "patch_icpp(1)%z_centroid": 0.5 * (Lz0 + Lz1),
    "patch_icpp(1)%length_z": Lz,
    "patch_icpp(1)%vel(3)": 0.0,
    "patch_icpp(1)%vel(1)": u_inf,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%pres": p_inf,
    "patch_icpp(1)%alpha_rho(1)": rho_inf,
    "patch_icpp(1)%alpha(1)": 1.0,

    # Reacting carbon particles
    "ib": "T",
    "ib_flux_wall": "T",
    "ib_wall_order": 2,
    "ib_second_order_vel": "F",
    "ib_ip_interp": 2,
    "ib_visc_compact": "T",

    # Fluid properties
    "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
    "fluid_pp(1)%eos": "stiffened_gas",
    "fluid_pp(1)%pi_inf": 0.0,
    "fluid_pp(1)%Re(1)": 1.0 / mu_inf,

    # Output
    "omega_wrt(3)": "T",
    "schlieren_wrt": "T",
    "schlieren_alpha(1)": 5.0,
    "parallel_io": "T",
    "format": "silo",
    "precision": "double",
    "prim_vars_wrt": "T",
    "ib_state_wrt": "T",
    "ib_heat_wrt": "T",
    "ib_surface_wrt": "T",
    "ib_force_wrt": "T",  # drag history in D/ib_forces.dat
    "ib_force_stride": 1,
}


# ----------------------------------------------------------------------
# IBM patches
#
# Build one centered stationary sphere from points.in.
# Centroid nudged by (dx/3, dx/5, dx/7) off the grid symmetry planes.

case["num_ibs"] = N_particles


for ib_idx, (x_ib, y_ib, z_ib, D_ib) in enumerate(particles, start=1):
    case[f"patch_ib({ib_idx})%geometry"] = 8
    case[f"patch_ib({ib_idx})%x_centroid"] = float(x_ib + x_off)
    case[f"patch_ib({ib_idx})%y_centroid"] = float(y_ib + y_off)
    case[f"patch_ib({ib_idx})%z_centroid"] = float(z_ib + z_off)
    case[f"patch_ib({ib_idx})%radius"] = float(D_ib/2.)
    case[f"patch_ib({ib_idx})%slip"] = "F"
    case[f"patch_ib({ib_idx})%thermal_bc"] = thermal_bc
    case[f"patch_ib({ib_idx})%Twall"] = Twall
    if thermal_bc in (2, 3):
        case[f"patch_ib({ib_idx})%emissivity"] = emissivity
        case[f"patch_ib({ib_idx})%T_rad"] = T_rad
    if thermal_bc == 3:
        case[f"patch_ib({ib_idx})%rho_solid"] = rho_particle
        case[f"patch_ib({ib_idx})%cp_solid"] = cp_solid
        case[f"patch_ib({ib_idx})%heat_power"] = heat_power
    if thermal_bc in (1, 2, 3):
        case[f"patch_ib({ib_idx})%thermal_layer"] = thermal_layer
    case[f"patch_ib({ib_idx})%surface_reaction"] = surface_reaction

    case[f"patch_ib({ib_idx})%v_blow"] = v_blow
    case[f"patch_ib({ib_idx})%inj_species"] = inj_species

    case[f"patch_ib({ib_idx})%mass"] = particle_mass
    case[f"patch_ib({ib_idx})%moving_ibm"] = moving_ibm
    case[f"patch_ib({ib_idx})%vel(1)"] = 0.0
    case[f"patch_ib({ib_idx})%vel(2)"] = 0.0
    case[f"patch_ib({ib_idx})%vel(3)"] = 0.0
    case[f"patch_ib({ib_idx})%angular_vel(3)"] = 0.0
    case[f"patch_ib({ib_idx})%angular_vel(1)"] = 0.0
    case[f"patch_ib({ib_idx})%angular_vel(2)"] = 0.0


# ----------------------------------------------------------------------
# Species fields
# ----------------------------------------------------------------------

for i in range(len(Y_inf_vec)):
    case[f"patch_icpp(1)%Y({i + 1})"] = float(Y_inf_vec[i])
    case[f"chem_wrt_Y({i + 1})"] = "T"


if __name__ == "__main__":
    print(json.dumps(case))


# ============================================================
# ============================================================

# ============================================================
# 7. DIAGNOSTICS
# ============================================================

# Store lead particle and other values for print out
x_cyl = particles[0][0] + x_off
y_cyl = particles[0][1] + yshift + y_off
z_sph = particles[0][2] + z_off
r_cyl = particles[0][3]/2
Ncells = cells_per_D
dt_est = dt
NT_est = NT

diagnostics = {
    "p_inf": p_inf,
    "T_inf": T_inf,
    "rho_inf": rho_inf,
    "mu_inf": mu_inf,
    "a_inf": a_inf,
    "u_inf": u_inf,
    "Mach": Mach_check,
    "Re_D": Re_check,
    "D": D,
    "x_cyl": x_cyl,
    "y_cyl": y_cyl,
    "r_cyl": r_cyl,
    "z_sph": z_sph,
    "Lz": Lz,
    "dz": dz,
    "Nz": Nz,
    "alpha_inf": alpha_inf,
    "T_rad": T_rad,
    "emissivity": emissivity,
    "Lx0": Lx0,
    "Lx1": Lx1,
    "Ly0": Ly0,
    "Ly1": Ly1,
    "Lx": Lx,
    "Ly": Ly,
    "dx": dx,
    "dy": dy,
    "yshift": yshift,
    "Nx": Nx,
    "Ny": Ny,
    "Ncells": Ncells,
    "cells_per_D": cells_per_D,
    "T_wall": Twall,
    "thermal_bc": thermal_bc,
    "thermal_layer": thermal_layer,
    "transport_dt": transport_dt,
    "low_Mach": low_Mach,
    "Lz0": Lz0,
    "Lz1": Lz1,
    "surface_reaction": surface_reaction,
    "Tstar": Tstar,
    "t_final": Tend,
    "t_save": t_save,
    "dt_est": dt_est,
    "NT_est": NT_est,
}


def write_diagnostics():

    filename = os.path.join(current_dir, "data.dat")

    with open(filename, "w") as f:

        f.write("# Single carbon-sphere benchmark\n")
        f.write("# Generated automatically by case.py\n\n")

        for key, value in diagnostics.items():
            f.write(f"{key:18s} {value}\n")

        f.write("\n# Freestream species mass fractions\n")

        for species, value in Y_inf.items():
            f.write(f"Y_{species:14s} {value:.12e}\n")

    print(
        "\nSingle carbon-sphere benchmark\n"
        "---------------------------------",
        file=sys.stderr,
    )

    for key, value in diagnostics.items():
        print(f"{key:18s} = {value}", file=sys.stderr)

    print("\nOutput:", file=sys.stderr)
    print(filename, file=sys.stderr)


# ============================================================
# 8. EMIT MFC CASE
# ============================================================

if __name__ == "__main__":

    write_diagnostics()

