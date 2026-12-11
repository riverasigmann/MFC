#!/usr/bin/env python3
"""
Plots for a finished run of case.py (or smoke_test/): carbon flux and surface temperature against time, and against the angle
from the front stagnation point (Kestel 2016, Figs 3.13-3.15 style). Reads D/ib_heat.dat, D/ib_surface_<rank>_<save>.dat and the
radius, centroid, inflow speed and t_save from simulation.inp / pre_process.inp, so it needs no settings.

    ./build/venv/bin/python3 cases/3D_reacting_carbon_particle/plot_particle.py cases/3D_reacting_carbon_particle/smoke_test

Writes particle_history.png, particle_surface.png and particle_surface.csv (angle bins of the last save) into the run folder.
Flux is the area mean of the surface-solve mass flux, m'' = sum(area*mdot)/sum(area); theta = 0 faces the inflow (+x flow).
"""

import argparse
import glob
import os
import re
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

parser = argparse.ArgumentParser()
parser.add_argument("run", help="Run folder holding D/ and simulation.inp.")
parser.add_argument("--bins", type=int, default=18, help="Angle bins over 0-180 deg.")
parser.add_argument("--save", type=int, default=None, help="Save index for the angle plot (default: last).")
args = parser.parse_args()


def read_inp(path):
    """key = value pairs of an MFC .inp namelist."""
    vals = {}
    with open(path) as f:
        for line in f:
            m = re.match(r"\s*(\S+)\s*=\s*'?([^'\n]*)'?\s*$", line)
            if m:
                vals[m.group(1)] = m.group(2)
    return vals


inp = read_inp(os.path.join(args.run, "pre_process.inp"))
inp.update(read_inp(os.path.join(args.run, "simulation.inp")))
R = float(inp["patch_ib(1)%radius"])
D = 2.0 * R
ctr = np.array([float(inp.get(f"patch_ib(1)%{a}_centroid", 0.0)) for a in "xyz"])
u_inf = float(inp.get("bc_x%vel_in(1)", inp.get("patch_icpp(1)%vel(1)")))
t_save = float(inp["t_save"])
tau = D / u_inf  # convective time D/U

# Surface records grouped by save (one file per rank): x y z ib nx ny nz area T_wall mdot
saves = defaultdict(list)
for path in glob.glob(os.path.join(args.run, "D", "ib_surface_*_*.dat")):
    saves[int(re.search(r"_(\d+)\.dat$", path).group(1))].append(path)
if not saves:
    raise SystemExit(f"No D/ib_surface_*.dat in {args.run}")
surf = {}
for s, paths in sorted(saves.items()):
    blocks = [b for b in (np.loadtxt(p, ndmin=2) for p in paths if os.path.getsize(p) > 0) if b.size]  # ranks away from the sphere write empty files
    if blocks:
        surf[s] = np.vstack(blocks)
if not surf:
    raise SystemExit(f"All D/ib_surface_*.dat in {args.run} are empty")


def area_mean(d):
    A = d[:, 7]
    return A.sum(), (A * d[:, 8]).sum() / A.sum(), (A * d[:, 9]).sum() / A.sum()


# Time history: ib_heat.dat column 3 (gasification rate) over the surface area, and the area-mean Ts at each save
heat = np.loadtxt(os.path.join(args.run, "D", "ib_heat.dat"), ndmin=2)
A_last = area_mean(surf[max(surf)])[0]
s_idx = np.array(sorted(surf))
Ts_hist = np.array([area_mean(surf[s])[1] for s in s_idx])

fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
ax[0].plot(heat[:, 1] / tau, heat[:, 2] / A_last, lw=1.2)
ax[0].set_ylabel(r"mean carbon flux $\dot m''$ [kg/m$^2$/s]")
ax[1].plot(s_idx * t_save / tau, Ts_hist, "o-", lw=1.2)
ax[1].set_ylabel(r"mean $T_s$ [K]")
ax[1].set_xlabel(r"$t\,U_\infty/D$")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(args.run, "particle_history.png"), dpi=150)

# Angle from the front stagnation point, binned area means of the chosen save
s = max(surf) if args.save is None else args.save
d = surf[s]
r = d[:, 0:3] - ctr
theta = np.degrees(np.arccos(np.clip(-r[:, 0] / np.linalg.norm(r, axis=1), -1.0, 1.0)))
edges = np.linspace(0.0, 180.0, args.bins + 1)
k = np.clip(np.digitize(theta, edges) - 1, 0, args.bins - 1)
A = d[:, 7]
Ab = np.bincount(k, A, args.bins)
ok = Ab > 0
mid = 0.5 * (edges[1:] + edges[:-1])[ok]
flux_b = (np.bincount(k, A * d[:, 9], args.bins)[ok]) / Ab[ok]
Ts_b = (np.bincount(k, A * d[:, 8], args.bins)[ok]) / Ab[ok]

fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
ax[0].scatter(theta, d[:, 9], s=4, alpha=0.3, color="0.5", label="surface points")
ax[0].plot(mid, flux_b, "o-", lw=1.5, label="bin mean")
ax[0].set_ylabel(r"local $\dot m''$ [kg/m$^2$/s]")
ax[0].legend()
ax[1].scatter(theta, d[:, 8], s=4, alpha=0.3, color="0.5")
ax[1].plot(mid, Ts_b, "o-", lw=1.5)
ax[1].set_ylabel(r"local $T_s$ [K]")
ax[1].set_xlabel(r"angle from front stagnation point $\theta$ [deg]")
ax[0].set_title(f"save {s}, t U/D = {s * t_save / tau:.1f}")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(args.run, "particle_surface.png"), dpi=150)
np.savetxt(
    os.path.join(args.run, "particle_surface.csv"),
    np.column_stack([mid, flux_b, Ts_b]),
    delimiter=",",
    header="theta_deg,flux_kg_m2_s,Ts_K",
    comments="",
)

Atot, Ts_m, fl_m = area_mean(d)
print(f"D = {D * 1e6:.1f} um  U = {u_inf:.2f} m/s  D/U = {tau:.3e} s  saves {s_idx.min()}-{s_idx.max()}  points {len(d)}")
print(f"save {s}: area {Atot:.4e} m^2 (pi D^2 = {np.pi * D * D:.4e})  mean flux {fl_m:.4f} kg/m^2/s  mean Ts {Ts_m:.1f} K")
print(f"stagnation (first bin) flux {flux_b[0]:.4f}, rear (last bin) flux {flux_b[-1]:.4f}")
