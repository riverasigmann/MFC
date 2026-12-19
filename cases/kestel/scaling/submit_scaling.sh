#!/usr/bin/env bash
# GPU scaling study for the Kestel Tier 1 sphere (T2000, 17.3 M cells).
# Each job restarts from save SAVE (default 10, i.e. t* = 10) of the finished Tier 1 T2000 run and
# times t* = 0.15 (~280 steps). The big field file is symlinked as save index 1 and is only read;
# the small IB/grid files are copied. Each job writes one new save (index 2) in its own folder.
#
# Usage (from anywhere, on a Tuolumne login node):
#   bash submit_scaling.sh build                 # one-time case-optimized build (login node, ~minutes)
#   bash submit_scaling.sh submit                # submit every row in runs.txt
#   bash submit_scaling.sh submit N1 N2          # submit only some rows
#   bash submit_scaling.sh submit fresh_N1 fresh_N4   # the two fresh-start (t* 0-0.2) jobs
#   bash submit_scaling.sh dry N1                # print the commands, submit nothing
#
# Env overrides: MFC_ROOT (default below), PARTITION (default pdebug), BUILD_JOBS (default 16),
#   GPU (default mp), SRC (restart_data of the finished run), SAVE (save index to restart from), SCALING_TSTAR (window, default 0.15).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MFC_ROOT="${MFC_ROOT:-/p/lustre5/riverasigman1/MFC-tlj-branch}"
PARTITION="${PARTITION:-pdebug}"
BUILD_JOBS="${BUILD_JOBS:-16}"
GPU="${GPU:-mp}"   # OpenMP offload build (amdflang); passed explicitly so a stale build/lock.yaml cannot make a CPU build
SRC="${SRC:-$MFC_ROOT/cases/kestel/kestel_tier1/T2000/restart_data}"
SAVE="${SAVE:-10}"
mode="${1:-}"; shift || true

cd "$MFC_ROOT"
source ./mfc.sh load -c t -m g >/dev/null
set -eo pipefail

if [[ "$mode" == "build" ]]; then
    # Builds pre_process + simulation with the case's WENO/Riemann/viscous settings baked in.
    # Every run in runs.txt (and kestel_tier1 T1500/T2000/T2500, Tier 2) shares this binary,
    # because grid size, node count, T_inf and Re are not baked in.
    set -x
    ./mfc.sh build -i "$HERE/base/case.py" --case-optimization -t pre_process simulation --gpu "$GPU" -j "$BUILD_JOBS"
    exit 0
fi

[[ "$mode" == "submit" || "$mode" == "dry" ]] || { sed -n 2,17p "${BASH_SOURCE[0]}"; exit 1; }
check_src() {
    for f in lustre_$SAVE.dat ib_state_$SAVE.dat; do
        [[ -f "$SRC/$f" ]] || { echo "Missing $SRC/$f (set SRC=... or SAVE=...)"; ls "$SRC" | head -40; exit 1; }
    done
}

link_restart() {  # $1 = run folder
    local rd="$1/restart_data" f b
    mkdir -p "$rd"
    for f in "$SRC"/*.dat; do
        b="$(basename "$f")"
        if [[ "$b" == lustre_$SAVE.dat ]]; then
            ln -sfn "$f" "$rd/lustre_1.dat"                  # 17M-cell field: read-only link
        elif [[ "$b" == *_$SAVE.dat ]]; then
            cp "$f" "$rd/${b%_$SAVE.dat}_1.dat"              # ib_state, ib_offset, ib_tcond, ib_wcol ...
        elif [[ ! "$b" =~ _[0-9]+\.dat$ ]]; then
            cp "$f" "$rd/$b"                                 # grid (lustre_x_cb.dat ...)
        fi
    done
}

want=("$@")
while read -r label nodes tpn opt wall start; do
    [[ -z "$label" || "$label" == \#* ]] && continue
    if (( ${#want[@]} )) && [[ ! " ${want[*]} " == *" $label "* ]]; then continue; fi

    dir="$HERE/runs/$label"
    flag=""; [[ "$opt" == "on" ]] && flag="--case-optimization"
    cmd=(./mfc.sh run "$dir/case.py" -e batch -c tuo -p "$PARTITION" -N "$nodes" -n "$tpn" -w "$wall" --name "ks-$label" --gpu "$GPU" -j "$BUILD_JOBS" $flag)

    if [[ "$mode" == "dry" ]]; then [[ "$start" == "fresh" ]] || check_src; echo "${cmd[*]}   # $start"; continue; fi
    if [[ -e "$dir/restart_data" ]]; then echo "SKIP $label: $dir exists (rm -rf it to rerun)"; continue; fi
    mkdir -p "$dir"
    cp "$HERE"/base/{case.py,points.in,*.yaml} "$dir/"
    [[ "$start" == "fresh" ]] || { check_src; link_restart "$dir"; }
    echo "=== $label: $nodes node(s) x $tpn GPU(s), case optimization $opt, $start ==="
    "${cmd[@]}"
done < "$HERE/runs.txt"
