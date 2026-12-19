#!/usr/bin/env bash
# GPU scaling study for the Kestel Tier 1 sphere (T2000, 17.3 M cells, t* = 0.2, ~370 steps).
#
# Usage (from anywhere, on a Tuolumne login node):
#   bash submit_scaling.sh build                 # one-time case-optimized build (login node, ~minutes)
#   bash submit_scaling.sh submit                # submit every row in runs.txt
#   bash submit_scaling.sh submit N1 N2          # submit only some rows
#   bash submit_scaling.sh dry N1                # print the commands, submit nothing
#
# Env overrides: MFC_ROOT (default below), PARTITION (default pdebug), BUILD_JOBS (default 16).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MFC_ROOT="${MFC_ROOT:-/p/lustre5/riverasigman1/MFC-tlj-branch}"
PARTITION="${PARTITION:-pdebug}"
BUILD_JOBS="${BUILD_JOBS:-16}"
mode="${1:-}"; shift || true

cd "$MFC_ROOT"
source ./mfc.sh load -c t -m g >/dev/null
set -eo pipefail

if [[ "$mode" == "build" ]]; then
    # Builds pre_process + simulation with the case's WENO/Riemann/viscous settings baked in.
    # Every run in runs.txt (and kestel_tier1 T1500/T2000/T2500, Tier 2) shares this binary,
    # because grid size, node count, T_inf and Re are not baked in.
    set -x
    ./mfc.sh build -i "$HERE/base/case.py" --case-optimization -t pre_process simulation -j "$BUILD_JOBS"
    exit 0
fi

[[ "$mode" == "submit" || "$mode" == "dry" ]] || { sed -n 2,11p "${BASH_SOURCE[0]}"; exit 1; }

want=("$@")
while read -r label nodes tpn opt wall; do
    [[ -z "$label" || "$label" == \#* ]] && continue
    if (( ${#want[@]} )) && [[ ! " ${want[*]} " == *" $label "* ]]; then continue; fi

    dir="$HERE/runs/$label"
    flag=""; [[ "$opt" == "on" ]] && flag="--case-optimization"
    cmd=(./mfc.sh run "$dir/case.py" -e batch -c tuo -p "$PARTITION" -N "$nodes" -n "$tpn" -w "$wall" --name "ks-$label" -j "$BUILD_JOBS" $flag)

    if [[ "$mode" == "dry" ]]; then echo "${cmd[*]}"; continue; fi
    if [[ -e "$dir/restart_data" ]]; then echo "SKIP $label: $dir already has output (delete it to rerun)"; continue; fi
    mkdir -p "$dir"
    cp "$HERE"/base/{case.py,points.in,*.yaml} "$dir/"
    echo "=== $label: $nodes node(s) x $tpn GPU(s), case optimization $opt ==="
    "${cmd[@]}"
done < "$HERE/runs.txt"
