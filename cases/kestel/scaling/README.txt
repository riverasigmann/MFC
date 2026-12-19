GPU scaling + case-optimization timing study (Kestel Tier 1 sphere)
====================================================================
base/      Tier 1 T2000 case restarted from save 10 (t* = 10) of the finished
           kestel_tier1/T2000 run, advanced t* = 0.15 (~280 steps), so the timing is in
           the settled flow, not the start-up transient. Same 300 x 240 x 240 = 17.3 M
           cells, IB, surface chemistry, ib_heat/ib_force histories as production.
           The 17M-cell field file is symlinked (read only, as save index 1); the small
           IB/grid files are copied. Each job writes one new save (index 2, ~2-3 GB):
           rm runs/*/restart_data/*_2.dat afterwards to free the space.
           Other save: SAVE=15 bash submit_scaling.sh submit. Other run: SRC=<restart_data>.
runs.txt   One row per job: label, nodes, tasks (GPUs) per node, case optimization, walltime, start.
           fresh_N1 / fresh_N4: fresh start (pre_process + simulation), t* 0 to 0.2, to see
           whether the start-up transient changes which node count is best.
submit_scaling.sh   build | submit [labels] | dry [labels]. Copies base/ into runs/<label>/
           (separate folders so outputs don't collide) and calls ./mfc.sh run for each row.
scaling_summary.py  Table of s/step, parallel efficiency, GPU-hours per 37k-step run.

Steps on Tuolumne:
  cd /p/lustre5/riverasigman1/MFC-tlj-branch
  git fetch <fork remote> kestel-cases && git checkout <fork remote>/kestel-cases -- cases/kestel/scaling
  bash cases/kestel/scaling/submit_scaling.sh build      # once, login node
  bash cases/kestel/scaling/submit_scaling.sh submit     # 8 jobs, pdebug
  python3 cases/kestel/scaling/scaling_summary.py        # when they finish

Notes
- Case optimization only changes the simulation binary (WENO order, Riemann solver,
  viscous, num_fluids... are baked in). pre_process gets the same binary either way.
- Rebuild happens automatically when a baked-in parameter or a mechanism yaml changes.
  Grid size, T_inf, Re, emissivity, node count, t_stop do NOT trigger a rebuild.
- Under case optimization, edits to baked-in params need a rebuild (mfc.sh run does it).
- Restarts are rank-count independent (parallel_io single-file saves), so all node counts
  start from the same state. pre_process is skipped automatically (n_start > 0).
