#!/usr/bin/env python3
"""Summarize the scaling runs: python3 scaling_summary.py  (run in cases/kestel/scaling)

Reads runs/<label>/ks-<label>.out (MFC progress lines) and runs/<label>/time_data.dat.
s/step is the mean wall time per step over the last half of the run (skips start-up).
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = 300 * 240 * 240
STEP = re.compile(r"@ step (\d+) t/step\s+([0-9.Ee+-]+)s")

rows = []
for line in open(os.path.join(HERE, "runs.txt")):
    if not line.strip() or line.startswith("#"):
        continue
    label, nodes, tpn, opt, _ = line.split()
    gpus = int(nodes) * int(tpn)
    d = os.path.join(HERE, "runs", label)
    out = os.path.join(d, f"ks-{label}.out")
    steps = []
    if os.path.exists(out):
        for l in open(out, errors="ignore"):
            m = STEP.search(l)
            if m:
                steps.append(float(m.group(2)))
    tail = steps[len(steps) // 2:]
    sps = sum(tail) / len(tail) if tail else None
    grind = None
    td = os.path.join(d, "time_data.dat")
    if os.path.exists(td):
        last = open(td).read().split("\n")[-2].split()
        grind = float(last[2])
    rows.append((label, gpus, opt, len(steps), sps, grind))

ref = {r[2]: r for r in rows if r[1] == 4 and r[4]}  # 1 node of the same opt setting
print(f"{'run':10s} {'GPUs':>4s} {'opt':>4s} {'Mcell/GPU':>9s} {'steps':>6s} {'s/step':>8s} {'eff vs 1 node':>13s} {'GPU-h per 37k steps':>19s} {'ns/gp/eq/rhs':>12s}")
for label, gpus, opt, n, sps, grind in rows:
    mc = CELLS / gpus / 1e6
    if sps is None:
        print(f"{label:10s} {gpus:4d} {opt:>4s} {mc:9.2f}   (no output yet)")
        continue
    eff = ""
    if opt in ref:
        r = ref[opt]
        eff = f"{(r[4] * r[1]) / (sps * gpus):13.2f}"
    gh = sps * 37000 * gpus / 3600
    print(f"{label:10s} {gpus:4d} {opt:>4s} {mc:9.2f} {n:6d} {sps:8.3f} {eff:>13s} {gh:19.1f} {grind if grind else float('nan'):12.3f}")

by = {r[0]: r for r in rows}
for n in ("N1", "N4"):
    a, b = by.get(n), by.get(n + "_noopt")
    if a and b and a[4] and b[4]:
        print(f"Case-optimization speedup at {n}: {b[4] / a[4]:.2f}x")
