GPU scaling + case-optimization timing study (Kestel Tier 1 sphere)
====================================================================
base/      Tier 1 T2000 case, unchanged except t* = 0.2 (~370 steps) and a single
           restart save at the end. Same 300 x 240 x 240 = 17.3 M cells, IB, surface
           chemistry, ib_heat/ib_force histories as the production runs.
runs.txt   One row per job: label, nodes, tasks (GPUs) per node, case optimization, walltime.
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
- Timing covers the first t* = 0.2, where IB surface-solve failures are most frequent,
  so s/step may be a bit pessimistic vs. the production average. Relative numbers hold.
