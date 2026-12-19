#!/usr/bin/env python3
"""Summarize the scaling runs: python3 scaling_summary.py  (run from anywhere)

Reads runs/<label>/ks-<label>.out (MFC progress lines) and runs/<label>/time_data.dat.
s/step: mean wall time per step over the last half of a restart run, and over all but the first
5 steps of a fresh run (so it includes the start-up transient).
Restart runs (settled flow, from a mid-run save) and fresh runs (t* 0 to 0.2) are listed separately.
"""
import os, re

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = 300 * 240 * 240
STEP = re.compile(r"@ step (\d+) t/step\s+([0-9.Ee+-]+)s")

rows = []
for line in open(os.path.join(HERE, "runs.txt")):
    if not line.strip() or line.startswith("#"):
        continue
    label, nodes, tpn, opt, _, start = line.split()
    gpus = int(nodes) * int(tpn)
    d = os.path.join(HERE, "runs", label)
    out = os.path.join(d, f"ks-{label}.out")
    steps = []
    if os.path.exists(out):
        for l in open(out, errors="ignore"):
            m = STEP.search(l)
            if m:
                steps.append(float(m.group(2)))
    tail = steps[5:] if start == "fresh" else steps[len(steps) // 2:]
    sps = sum(tail) / len(tail) if tail else None
    grind = None
    td = os.path.join(d, "time_data.dat")
    if os.path.exists(td):
        grind = float(open(td).read().split("\n")[-2].split()[2])
    rows.append(dict(label=label, gpus=gpus, opt=opt, start=start, n=len(steps), sps=sps, grind=grind))

hdr = f"{'run':10s} {'GPUs':>4s} {'opt':>4s} {'Mcell/GPU':>9s} {'steps':>6s} {'s/step':>8s} {'eff vs 1 node':>13s} {'GPU-h per 37k steps':>19s} {'ns/gp/eq/rhs':>12s}"
titles = {"restart": "Settled flow (restart from mid-run save)", "fresh": "Start-up transient (fresh start, t* 0 to 0.2)"}
for start in ("restart", "fresh"):
    group = [r for r in rows if r["start"] == start]
    if not group:
        continue
    print(f"\n{titles[start]}\n{hdr}")
    ref = {r["opt"]: r for r in group if r["gpus"] == 4 and r["sps"]}  # 1 node, same opt setting
    for r in group:
        mc = CELLS / r["gpus"] / 1e6
        if r["sps"] is None:
            print(f"{r['label']:10s} {r['gpus']:4d} {r['opt']:>4s} {mc:9.2f}   (no output yet)")
            continue
        eff = ""
        if r["opt"] in ref:
            f = ref[r["opt"]]
            eff = f"{(f['sps'] * f['gpus']) / (r['sps'] * r['gpus']):13.2f}"
        gh = r["sps"] * 37000 * r["gpus"] / 3600
        g = r["grind"] if r["grind"] else float("nan")
        print(f"{r['label']:10s} {r['gpus']:4d} {r['opt']:>4s} {mc:9.2f} {r['n']:6d} {r['sps']:8.3f} {eff:>13s} {gh:19.1f} {g:12.3f}")

by = {r["label"]: r for r in rows}
print()
for n in ("N1", "N4"):
    a, b = by.get(n), by.get(n + "_noopt")
    if a and b and a["sps"] and b["sps"]:
        print(f"Case-optimization speedup at {n}: {b['sps'] / a['sps']:.2f}x")
    f = by.get("fresh_" + n)
    if a and f and a["sps"] and f["sps"]:
        print(f"Start-up / settled s/step at {n}: {f['sps'] / a['sps']:.2f}x")
