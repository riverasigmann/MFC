#!/usr/bin/env python3
"""
Tier 1 post-processing: compare the Kestel sphere runs with Kestel's thesis (Ch. 3).

Reads, for every run folder under kestel_tier1/ (T1500, T2000, T2500, T1500_nogas, ... ; *_6h copies are skipped):
    data.dat                       written by case.py: T_inf, u_inf, D, sphere centre
    D/ib_heat.dat                  per step: gid, t, mdot [kg/s], mdot_face, Q, Twall
    D/ib_surface_<rank>_<save>.dat per save and rank: x y z ib nx ny nz area T_wall mdot''

Writes into kestel_tier1/figures_compare/:
    1_flux_vs_Tinf.png      area-averaged carbon flux vs T_inf, ours vs Kestel Table 3.3
    2_flux_history.png      flux vs t* = t U/D (is it steady?)
    3_Ts_vs_angle.png       surface temperature vs angle from the front stagnation point
    4_flux_vs_angle.png     local carbon flux vs angle (compare shape with Kestel Fig. 3.14b, 2000 K)
    5_Ts_rise_vs_Tinf.png   mean Ts - T_inf vs T_inf, ours vs Kestel Fig. 3.25b (200 um)
    summary.csv             one row per run

Usage (on Tuolumne, with MFC's Python, which has numpy and matplotlib):
    /p/lustre5/riverasigman1/MFC-tlj-branch/build/venv/bin/python3 kestel_tier1_plots.py \
        /p/lustre5/riverasigman1/MFC-tlj-branch/cases/kestel/kestel_tier1
Optional:
    --kestel-ts FILE   CSV with columns T_inf,dTs to replace the built-in Fig. 3.25b readings
    --avg-frac 0.1     fraction of the run (at the end) averaged for the flux
"""

import argparse
import csv
import glob
import math
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Kestel (2016) thesis Table 3.3: carbon flux, d = 200 um, Re = 10, dry air, 1 atm (DRM22 gas chemistry)
KESTEL_FLUX = {1500.0: 0.141, 2000.0: 0.227, 2500.0: 0.272}
# Kestel thesis Fig. 3.25b (p. 71): Ts - T_inf at dp = 200 um, Re = 10, dry air, read off the plot (+-15 K)
KESTEL_DTS = {1500.0: 445.0, 2000.0: 385.0, 2500.0: 305.0}

# Categorical slots, fixed order (blue, orange, aqua, yellow); text stays in neutral inks
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0, "legend.frameon": False,
})


def read_data_dat(path):
    vals = {}
    with open(path) as f:
        for line in f:
            s = line.split()
            if len(s) == 2 and not s[0].startswith("#"):
                try:
                    vals[s[0]] = float(s[1])
                except ValueError:
                    vals[s[0]] = s[1]
    return vals


def read_ib_heat(path):
    rows = []
    with open(path, "rb") as f:
        for raw in f:
            raw = raw.replace(b"\x00", b"").strip()   # unwritten rows read back as NUL bytes
            if not raw:
                continue
            try:
                rows.append([float(v) for v in raw.split()])
            except ValueError:
                continue
    a = np.array([r for r in rows if len(r) >= 6])
    return a[:, 1], a[:, 2]          # t [s], mdot [kg/s]


def read_last_surface(ddir):
    files = glob.glob(os.path.join(ddir, "ib_surface_*_*.dat"))
    if not files:
        return None, None
    saves = {}
    for f in files:
        m = re.search(r"ib_surface_(\d+)_(\d+)\.dat$", f)
        if m:
            saves.setdefault(int(m.group(2)), []).append(f)
    last = max(saves)
    parts = [np.loadtxt(f, ndmin=2) for f in saves[last] if os.path.getsize(f) > 0]
    return np.vstack(parts), last


def angle_bins(theta, w, val, width=5.0):
    edges = np.arange(0.0, 180.0 + width, width)
    idx = np.clip(np.digitize(theta, edges) - 1, 0, len(edges) - 2)
    num = np.bincount(idx, w * val, len(edges) - 1)
    den = np.bincount(idx, w, len(edges) - 1)
    ok = den > 0
    return 0.5 * (edges[:-1] + edges[1:])[ok], num[ok] / den[ok]


def label_for(name, info):
    extra = name.split("_", 1)[1] if "_" in name else ""
    base = f"{info['T_inf']:.0f} K"
    return f"{base}, {extra.replace('nogas', 'no gas reactions')}" if extra else base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tier1_dir")
    ap.add_argument("--kestel-ts", default=None)
    ap.add_argument("--avg-frac", type=float, default=0.1)
    args = ap.parse_args()

    root = os.path.abspath(args.tier1_dir)
    out = os.path.join(root, "figures_compare")
    os.makedirs(out, exist_ok=True)

    runs = []
    for d in sorted(glob.glob(os.path.join(root, "T*"))):
        name = os.path.basename(d)
        if name.endswith("_6h") or not os.path.isfile(os.path.join(d, "D", "ib_heat.dat")):
            continue
        info = read_data_dat(os.path.join(d, "data.dat"))
        D, U, Tinf = info["D"], info["u_inf"], info["T_inf"]
        area = math.pi * D**2
        t, mdot = read_ib_heat(os.path.join(d, "D", "ib_heat.dat"))
        flux_t = mdot / area
        n_avg = max(1, int(len(t) * args.avg_frac))
        r = dict(name=name, info=info, t=t, tstar=t * U / D, flux_t=flux_t,
                 flux=float(np.mean(flux_t[-n_avg:])), T_inf=Tinf)
        surf, save = read_last_surface(os.path.join(d, "D"))
        if surf is not None:
            xc, yc, zc = info.get("x_cyl", 0.0), info.get("y_cyl", 0.0), info.get("z_sph", 0.0)
            dx, dy, dz = surf[:, 0] - xc, surf[:, 1] - yc, surf[:, 2] - zc
            rr = np.sqrt(dx**2 + dy**2 + dz**2)
            theta = np.degrees(np.arccos(np.clip(-dx / np.where(rr > 0, rr, 1.0), -1, 1)))   # 0 = front (flow is +x)
            w, Ts, mloc = surf[:, 7], surf[:, 8], surf[:, 9]
            r.update(theta=theta, w=w, Ts=Ts, mloc=mloc, save=save,
                     Ts_mean=float(np.sum(w * Ts) / np.sum(w)), Ts_min=float(Ts.min()), Ts_max=float(Ts.max()),
                     flux_surf=float(np.sum(w * mloc) / np.sum(w)))
        runs.append(r)
        print(f"{name:14s} T_inf={Tinf:.0f}  flux={r['flux']:.4f} kg/m2/s"
              + (f"  Ts mean={r['Ts_mean']:.0f} K (save {r['save']})" if "Ts_mean" in r else "  (no ib_surface files)"))

    if not runs:
        sys.exit(f"No run folders with D/ib_heat.dat found under {root}")

    # Stable colour per run: base temperatures first in T order, then variants
    base = sorted([r for r in runs if "_" not in r["name"]], key=lambda r: r["T_inf"])
    var = [r for r in runs if "_" in r["name"]]
    for i, r in enumerate(base + var):
        r["color"] = COLORS[i % len(COLORS)]
        r["label"] = label_for(r["name"], r["info"])

    # 1. Flux vs T_inf
    fig, ax = plt.subplots(figsize=(6, 4))
    kT = sorted(KESTEL_FLUX)
    ax.plot(kT, [KESTEL_FLUX[T] for T in kT], color=INK2, marker="s", ms=8, lw=1.5, ls="--",
            label="Kestel Table 3.3")
    bx = [r["T_inf"] for r in base]
    ax.plot(bx, [r["flux"] for r in base], color=COLORS[0], marker="o", ms=8, label="MFC (this work)")
    for r in base:
        k = KESTEL_FLUX.get(round(r["T_inf"], 0))
        if k:
            ax.annotate(f"{100 * (r['flux'] - k) / k:+.0f}%", (r["T_inf"], r["flux"]), textcoords="offset points",
                        xytext=(8, 6), color=INK, fontsize=9)
    for r in var:
        ax.plot([r["T_inf"]], [r["flux"]], marker="D", ms=8, color=r["color"], ls="none", label=f"MFC, {r['label']}")
    ax.set_xlabel("Ambient temperature T∞ (K)")
    ax.set_ylabel("Carbon flux (kg m⁻² s⁻¹)")
    ax.set_title("Carbon flux, 200 µm sphere, Re = 10, dry air", loc="left", color=INK)
    ax.legend(loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(out, "1_flux_vs_Tinf.png")); plt.close(fig)

    # 2. Flux history
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for r in base + var:
        ax.plot(r["tstar"], r["flux_t"], color=r["color"], label=r["label"])
        k = KESTEL_FLUX.get(round(r["T_inf"], 0))
        if k and "_" not in r["name"]:
            ax.axhline(k, color=r["color"], lw=1, ls=":")
    ax.set_ylim(0, 1.6 * max(r["flux"] for r in runs))
    ax.set_xlabel("Convective time t* = t U∞ / D")
    ax.set_ylabel("Carbon flux (kg m⁻² s⁻¹)")
    ax.set_title("Flux history (dotted: Kestel Table 3.3)", loc="left", color=INK)
    ax.legend(loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(out, "2_flux_history.png")); plt.close(fig)

    surf_runs = [r for r in base + var if "theta" in r]

    # 3. Ts vs angle: one panel per T_inf, each with its own T_inf and Kestel lines
    temps = sorted({r["T_inf"] for r in surf_runs})
    if temps:
        fig, axes = plt.subplots(1, len(temps), figsize=(4.2 * len(temps), 4), squeeze=False)
        for ax, T in zip(axes[0], temps):
            for r in [q for q in surf_runs if q["T_inf"] == T]:
                th, v = angle_bins(r["theta"], r["w"], r["Ts"])
                ax.plot(th, v, color=r["color"], label="MFC" + (", no gas reactions" if "nogas" in r["name"] else ""))
            k = KESTEL_DTS.get(round(T, 0))
            if k:
                ax.axhline(T + k, color=INK, lw=1.4, ls="--", label=f"Kestel mean T_s ({T + k:.0f} K)")
            ax.axhline(T, color=INK2, lw=1.0, ls=":", label=f"Ambient T∞ ({T:.0f} K)")
            ax.set_ylim(T - 50, T + 700)
            ax.set_xlim(0, 180); ax.set_xticks(range(0, 181, 45))
            ax.set_title(f"T∞ = {T:.0f} K", loc="left", color=INK)
            ax.set_xlabel("Angle from front stagnation point θ (deg)")
            ax.legend(loc="best", fontsize=8)
        axes[0][0].set_ylabel("Surface temperature T_s (K)")
        fig.suptitle("Surface temperature around the sphere: MFC (solid) vs Kestel Fig. 3.25b mean (dashed)",
                     x=0.01, ha="left", color=INK, fontsize=11)
        fig.tight_layout(); fig.savefig(os.path.join(out, "3_Ts_vs_angle.png")); plt.close(fig)

    # 4. Local flux vs angle
    if surf_runs:
        fig, ax = plt.subplots(figsize=(6.5, 4))
        for r in surf_runs:
            th, v = angle_bins(r["theta"], r["w"], r["mloc"])
            ax.plot(th, v, color=r["color"], label=r["label"])
        ax.set_xlim(0, 180); ax.set_xticks(range(0, 181, 30))
        ax.set_xlabel("Angle from front stagnation point θ (deg)")
        ax.set_ylabel("Local carbon flux (kg m⁻² s⁻¹)")
        ax.set_title("Local carbon flux around the sphere (compare 2000 K with Kestel Fig. 3.14b)", loc="left",
                     color=INK, fontsize=10)
        ax.legend(loc="best")
        fig.tight_layout(); fig.savefig(os.path.join(out, "4_flux_vs_angle.png")); plt.close(fig)

    # 5. Mean Ts - T_inf vs T_inf
    if surf_runs:
        fig, ax = plt.subplots(figsize=(6, 4))
        sb = [r for r in base if "Ts_mean" in r]
        ax.plot([r["T_inf"] for r in sb], [r["Ts_mean"] - r["T_inf"] for r in sb], color=COLORS[0], marker="o", ms=8,
                label="MFC (this work), area mean")
        for r in var:
            if "Ts_mean" in r:
                ax.plot([r["T_inf"]], [r["Ts_mean"] - r["T_inf"]], marker="D", ms=8, color=r["color"], ls="none",
                        label=f"MFC, {r['label']}")
        kt = sorted(KESTEL_DTS.items())
        lab = "Kestel Fig. 3.25b (200 µm, read off plot)"
        if args.kestel_ts:
            with open(args.kestel_ts) as f:
                kt = sorted((float(row["T_inf"]), float(row["dTs"])) for row in csv.DictReader(f))
            lab = "Kestel (your values)"
        ax.plot([a for a, _ in kt], [b for _, b in kt], color=INK2, marker="s", ms=8, ls="--", lw=1.5, label=lab)
        ax.set_xlabel("Ambient temperature T∞ (K)")
        ax.set_ylabel("T_s − T∞ (K)")
        ax.set_title("Surface temperature rise", loc="left", color=INK)
        ax.legend(loc="upper right")
        fig.tight_layout(); fig.savefig(os.path.join(out, "5_Ts_rise_vs_Tinf.png")); plt.close(fig)

    with open(os.path.join(out, "summary.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["run", "T_inf_K", "flux_kg_m2_s", "kestel_flux", "diff_pct", "Ts_mean_K", "Ts_min_K",
                     "Ts_max_K", "kestel_dTs", "flux_from_surface_points", "t_end_s", "tstar_end"])
        for r in base + var:
            k = KESTEL_FLUX.get(round(r["T_inf"], 0)) if "_" not in r["name"] else None
            wr.writerow([r["name"], f"{r['T_inf']:.0f}", f"{r['flux']:.4f}", k or "",
                         f"{100 * (r['flux'] - k) / k:+.1f}" if k else "",
                         f"{r.get('Ts_mean', float('nan')):.0f}", f"{r.get('Ts_min', float('nan')):.0f}",
                         f"{r.get('Ts_max', float('nan')):.0f}",
                         KESTEL_DTS.get(round(r["T_inf"], 0), "") if "_" not in r["name"] else "",
                         f"{r.get('flux_surf', float('nan')):.4f}",
                         f"{r['t'][-1]:.4e}", f"{r['tstar'][-1]:.1f}"])
    print(f"\nFigures and summary.csv written to {out}")


if __name__ == "__main__":
    main()
