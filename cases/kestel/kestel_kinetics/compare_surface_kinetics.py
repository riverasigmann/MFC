#!/usr/bin/env python3
"""Compare Kestel/Libby & Blake and Bradley/Chelliah carbon surface kinetics.

Usage: python3 compare_surface_kinetics.py KESTEL_YAML BRADLEY_YAML GAS_YAML OUTDIR

Plots the carbon-basis rate constant k_C (m/s): carbon consumed per unit
reactant concentration, k_C = nu_C * k, for C+O2, C+CO2 and C+H2O, against
surface temperature, with the O2 mass-transfer coefficient beta for a 200 um
sphere at Re 10 (Ranz-Marshall) for reference. Da_II = k / beta.
"""
import sys, os
import numpy as np
import cantera as ct
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

kes_f, bra_f, gas_f, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
T = np.linspace(1200, 3000, 181)

def carbon_k(yaml, reactant):
    s = ct.Interface(yaml, "carbon_surface")
    for i, r in enumerate(s.reactions()):
        if reactant in r.reactants and len(r.reactants) == 2:
            nuC = r.reactants["C(gr)"]
            k = []
            for t in T:
                s.TP = t, ct.one_atm
                k.append(nuC * s.forward_rate_constants[i])
            return np.array(k)
    return None

# O2 mass-transfer coefficient, d = 200 um, Re 10 (u fixed by freestream at 1500 K),
# properties at T (treated as film temperature)
gas = ct.Solution(gas_f)
Y = {"N2": 0.767, "O2": 0.232, "H2O": 0.001}
d = 200e-6
gas.TPY = 1500, ct.one_atm, Y
u = 10 * gas.viscosity / (gas.density * d)
beta = []
for t in T:
    gas.TPY = t, ct.one_atm, Y
    Dk = gas.mix_diff_coeffs[gas.species_index("O2")]
    Re = gas.density * u * d / gas.viscosity
    Sc = gas.viscosity / (gas.density * Dk)
    beta.append((2 + 0.6 * Re**0.5 * Sc**(1 / 3)) * Dk / d)
beta = np.array(beta)

reacts = [("O2", "C + O2 (2C + O2 → 2CO)"), ("CO2", "C + CO2 → 2CO (Boudouard)"), ("H2O", "C + H2O → CO + H2")]
c_kes, c_bra, c_ref = "#f47230", "#257de0", "#6b6b6b"
fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), sharey=True)
rows = []
for ax, (sp, title) in zip(axes, reacts):
    kb, kk = carbon_k(bra_f, sp), carbon_k(kes_f, sp)
    ax.semilogy(T, kb, color=c_bra, lw=2, label="Bradley/Chelliah (MFC)")
    ax.semilogy(T, kk, color=c_kes, lw=2, label="Libby & Blake (Kestel)")
    ax.semilogy(T, beta, color=c_ref, lw=1.5, ls="--", label="β O2, Re 10 (Ranz–Marshall)")
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("Surface temperature (K)")
    ax.grid(True, which="major", color="#e6e6e6", lw=0.8)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    for t in (1500, 1950, 2000, 2500):
        i = np.argmin(abs(T - t))
        rows.append((sp, t, kb[i], kk[i], kb[i] / kk[i], beta[i]))
axes[0].set_ylabel("Carbon-basis rate constant $k_C$ (m/s)")
axes[0].set_ylim(1e-4, 1e4)
axes[0].legend(frameon=False, fontsize=9, loc="lower right")
fig.suptitle("Carbon surface kinetics: MFC Bradley vs Kestel (Libby & Blake), carbon flux = $k_C$·[reactant]$_s$", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(out, "surface_kinetics_comparison.png"), dpi=200)
fig.savefig(os.path.join(out, "surface_kinetics_comparison.pdf"))

with open(os.path.join(out, "surface_kinetics_comparison.txt"), "w") as f:
    f.write("# carbon-basis k_C (m/s) at surface T; Da_II = k_C/beta uses O2 beta for all\n")
    f.write(f"{'react':5s} {'Ts_K':>6s} {'Bradley':>11s} {'Kestel':>11s} {'ratio_B/K':>10s} {'beta':>8s} {'Da_B':>9s} {'Da_K':>9s}\n")
    for sp, t, kb, kk, r, b in rows:
        f.write(f"{sp:5s} {t:6.0f} {kb:11.4g} {kk:11.4g} {r:10.3g} {b:8.3g} {kb/b:9.3g} {kk/b:9.3g}\n")
print(open(os.path.join(out, "surface_kinetics_comparison.txt")).read())
