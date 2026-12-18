#!/usr/bin/env python3
"""
Pull a 2-D plane and line profiles out of MFC restart files, without post_process.

The parallel_io restart file restart_data/lustre_<step>.dat holds each conserved variable as one global
(m+1)(n+1)(p+1) double array in Fortran order, so a z = const plane is one contiguous block per
variable and costs a few MB to read instead of the full 2.4 GB file.

Conserved layout for these cases (model_eqns 2, one fluid, chemistry):
  rho, rho*u, rho*v, rho*w, E, alpha, rho*Y_1 .. rho*Y_N   (N = species in the gas mechanism)
T and p are rebuilt with Cantera from (e, 1/rho, Y), e = E/rho - |u|^2/2.

Usage (from the case directory, with MFC's python env loaded so Cantera is available):
  python3 ../../tools/extract_plane.py . [--steps 0 12345 ...] [--out profiles]

Writes, per step: profiles/plane_z_<step>.npz (x, y, T, p, u, v, w, rho, Y_<species>),
profiles/line_x_<step>.csv (stagnation line through the sphere centre, along x) and
profiles/line_y_<step>.csv (line across the sphere centre, along y). Cells inside the sphere are NaN.
"""

import argparse
import glob
import json
import os
import subprocess
import sys

import numpy as np
import cantera as ct


def load_case(case_dir):
    out = subprocess.run([sys.executable, "case.py"], cwd=case_dir, capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def grid(c):
    m, n, p = c["m"], c["n"], c["p"]
    def cc(beg, end, k):
        d = (end - beg) / (k + 1)
        return beg + (np.arange(k + 1) + 0.5) * d
    return (cc(c["x_domain%beg"], c["x_domain%end"], m),
            cc(c["y_domain%beg"], c["y_domain%end"], n),
            cc(c["z_domain%beg"], c["z_domain%end"], p))


def read_plane(fname, nvars, shape, k):
    nx, ny, nz = shape
    ncell = nx * ny * nz
    size = os.path.getsize(fname)
    if size != nvars * ncell * 8:
        raise RuntimeError(f"{fname}: {size} bytes, expected {nvars}x{ncell}x8 = {nvars*ncell*8}; "
                           "layout or precision differs from what this script assumes")
    mm = np.memmap(fname, dtype=np.float64, mode="r")
    plane = np.empty((nvars, nx, ny))
    for v in range(nvars):
        off = v * ncell + k * nx * ny
        plane[v] = np.asarray(mm[off:off + nx * ny]).reshape((nx, ny), order="F")
    return plane


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("--steps", type=int, nargs="*", help="restart steps (default: all in restart_data)")
    ap.add_argument("--last", action="store_true", help="only the last restart step")
    ap.add_argument("--out", default="profiles")
    a = ap.parse_args()

    case_dir = os.path.abspath(a.case_dir)
    c = load_case(case_dir)
    gas = ct.Solution(c["cantera_file"])
    ns = gas.n_species
    nvars = 6 + ns
    x, y, z = grid(c)
    shape = (len(x), len(y), len(z))

    xc, yc, zc, R = (c["patch_ib(1)%x_centroid"], c["patch_ib(1)%y_centroid"],
                     c["patch_ib(1)%z_centroid"], c["patch_ib(1)%radius"])
    k = int(np.argmin(abs(z - zc)))
    j = int(np.argmin(abs(y - yc)))
    i = int(np.argmin(abs(x - xc)))

    rd = os.path.join(case_dir, "restart_data")
    if a.steps:
        steps = a.steps
    else:
        steps = sorted({int(n) for f in glob.glob(os.path.join(rd, "*.dat")) if os.path.isfile(f)
                        for n in [os.path.basename(f)[:-4].removeprefix("lustre_")] if n.isdigit()})
    if a.last:
        steps = steps[-1:]
    if not steps:
        raise SystemExit(f"no restart files in {rd}")
    os.makedirs(os.path.join(case_dir, a.out), exist_ok=True)

    X, Y = np.meshgrid(x, y, indexing="ij")
    inside = (X - xc) ** 2 + (Y - yc) ** 2 + (z[k] - zc) ** 2 < R ** 2

    for s in steps:
        fn = os.path.join(rd, f"lustre_{s}.dat")  # MPI builds name it lustre_<step>.dat
        if not os.path.isfile(fn):
            fn = os.path.join(rd, f"{s}.dat")
        q = read_plane(fn, nvars, shape, k)
        rho = q[0]
        u, v, w = q[1] / rho, q[2] / rho, q[3] / rho
        Yk = np.clip(q[6:] / rho, 0.0, None)
        Yk /= Yk.sum(axis=0)
        e = q[4] / rho - 0.5 * (u ** 2 + v ** 2 + w ** 2)

        ok = ~inside
        arr = ct.SolutionArray(gas, shape=int(ok.sum()))
        arr.UVY = e[ok], 1.0 / rho[ok], Yk[:, ok].T
        T = np.full(rho.shape, np.nan); T[ok] = arr.T
        P = np.full(rho.shape, np.nan); P[ok] = arr.P

        fields = {"rho": rho, "u": u, "v": v, "w": w, "T": T, "p": P}
        for sp, yv in zip(gas.species_names, Yk):
            fields[f"Y_{sp}"] = yv
        for f in fields.values():
            f[inside] = np.nan

        base = os.path.join(case_dir, a.out)
        np.savez_compressed(os.path.join(base, f"plane_z_{s}.npz"), x=x, y=y, z=z[k], step=s,
                            sphere=np.array([xc, yc, zc, R]), **fields)
        names = list(fields)
        hdr = ",".join(["x_over_D"] + names)
        D = 2 * R
        np.savetxt(os.path.join(base, f"line_x_{s}.csv"),
                   np.column_stack([(x - xc) / D] + [fields[n][:, j] for n in names]), delimiter=",", header=hdr, comments="")
        np.savetxt(os.path.join(base, f"line_y_{s}.csv"),
                   np.column_stack([(y - yc) / D] + [fields[n][i, :] for n in names]), delimiter=",",
                   header=hdr.replace("x_over_D", "y_over_D"), comments="")
        # Self-check: the inflow column must come back at T_inf and p_inf if the energy reference matches MFC's.
        T_in, p_in = np.nanmean(T[0]), np.nanmean(P[0])
        print(f"step {s}: plane z = {z[k]:.3e} m (sphere centre {zc:.3e}), T {np.nanmin(T):.0f}-{np.nanmax(T):.0f} K, "
              f"inflow T {T_in:.1f} K, p {p_in:.0f} Pa (case: p_inf {c['bc_x%pres_in']:.0f} Pa)")


if __name__ == "__main__":
    main()
