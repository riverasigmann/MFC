#!/usr/bin/env python3
"""
Plot the planes and line profiles written by extract_plane.py, one row per run.

Usage (MFC's Python has numpy and matplotlib):
  python3 plot_profiles.py OUT_DIR CASE_DIR [CASE_DIR ...]
e.g.
  python3 plot_profiles.py ../kestel_tier1/figures_profiles ../kestel_tier1/T1500 ../kestel_tier1/T2000 ../kestel_tier1/T2500
Uses the newest profiles/plane_z_<step>.npz in each case. Writes into OUT_DIR:
  6_plane_fields.png   T, Y_O2, Y_CO, Y_CO2 in the z plane through the sphere centre
  7_stagnation_line.png  T and species along y = z = centre (flow left to right)
  8_cross_line.png       T and species along y through the sphere centre (x = centre)
"""

import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIELDS = [("T", "T [K]"), ("Y_O2", "$Y_{O_2}$"), ("Y_CO", "$Y_{CO}$"), ("Y_CO2", "$Y_{CO_2}$")]
SPECIES = ["Y_O2", "Y_CO", "Y_CO2"]


def newest(case, pattern):
    files = glob.glob(os.path.join(case, "profiles", pattern))
    if not files:
        raise SystemExit(f"{case}: no profiles/{pattern}; run extract_plane.py first")
    return max(files, key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))


def read_csv(f):
    d = np.genfromtxt(f, delimiter=",", names=True)
    return d


def label(case):
    return os.path.basename(os.path.normpath(case))


def main():
    out, cases = sys.argv[1], sys.argv[2:]
    if not cases:
        raise SystemExit(__doc__)
    os.makedirs(out, exist_ok=True)

    # Planes
    fig, axs = plt.subplots(len(cases), len(FIELDS), figsize=(4.2 * len(FIELDS), 2.9 * len(cases)), squeeze=False)
    for r, case in enumerate(cases):
        d = np.load(newest(case, "plane_z_*.npz"))
        xc, yc, _, R = d["sphere"]
        D = 2 * R
        X, Y = np.meshgrid((d["x"] - xc) / D, (d["y"] - yc) / D, indexing="ij")
        for c, (key, name) in enumerate(FIELDS):
            ax = axs[r, c]
            pcm = ax.pcolormesh(X, Y, d[key], shading="auto", cmap="inferno" if key == "T" else "viridis")
            ax.add_patch(plt.Circle((0, 0), 0.5, color="w", fill=False, lw=0.8))
            ax.set_xlim(-3, 6); ax.set_ylim(-3, 3); ax.set_aspect("equal")
            fig.colorbar(pcm, ax=ax, shrink=0.8, label=name)
            if r == len(cases) - 1: ax.set_xlabel("x/D")
            if c == 0: ax.set_ylabel(f"{label(case)}\ny/D")
            if r == 0: ax.set_title(name + f"  (step {int(d['step'])})" if c == 0 else name)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "6_plane_fields.png"), dpi=150)
    plt.close(fig)

    # Lines
    for pattern, coord, fname, xlim in [("line_x_*.csv", "x_over_D", "7_stagnation_line.png", (-5, 10)),
                                        ("line_y_*.csv", "y_over_D", "8_cross_line.png", (-6, 6))]:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
        for i, case in enumerate(cases):
            d = read_csv(newest(case, pattern))
            col = f"C{i}"
            a1.plot(d[coord], d["T"], col, label=label(case))
            for sp, ls in zip(SPECIES, ["-", "--", ":"]):
                a2.plot(d[coord], d[sp], col, ls=ls, label=f"{label(case)} {sp[2:]}")
        for a in (a1, a2):
            a.axvspan(-0.5, 0.5, color="0.85")  # sphere
            a.set_xlim(*xlim); a.set_xlabel(coord.replace("_over_", "/"))
        a1.set_ylabel("T [K]"); a2.set_ylabel("mass fraction")
        a1.legend(); a2.legend(fontsize=7, ncol=len(cases))
        fig.tight_layout()
        fig.savefig(os.path.join(out, fname), dpi=150)
        plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
