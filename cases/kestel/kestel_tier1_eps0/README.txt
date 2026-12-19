Tier 1, surface radiation off, t* = 5 (Tom's 12-18 suggestions)
Copies of kestel_tier1/T1500, T2000, T2500 with only two lines changed in case.py:
  emissivity = 0.0   (was 1.0; no surface radiation)
  Tstar      = 5.0   (was 20; the Tier 1 flux is steady by t* ~ 5, Fig. 1b of the notes)
Everything else (grid, BCs, mechanisms, nudge, outputs) is identical, so 5 field saves
(1 per t*) plus ib_heat / ib_surface / ib_forces every step.
t_stop = 8.40e-5 / 5.23e-5 / 3.62e-5 s at 1500 / 2000 / 2500 K.

Compare with the baseline (emissivity 1) at the same t* = 5, read from the existing
k1-T* ib_heat.dat histories, so the only difference is radiation. Also compare the
IB surface-solve non-convergence counts (Tom suspects emissivity 1 strains the BC).

Run (from the MFC root, after source ./mfc.sh load -c t -m g). Each is about a quarter of
the t* = 20 runs (2.7-3.8 h on 16 GPUs), so about 1 h; 2 h walltime leaves margin and backfills better.
  ./mfc.sh run cases/kestel/kestel_tier1_eps0/T1500_eps0/case.py -c tuo -t pre_process simulation \
      -e batch -p pbatch -N 4 -n 4 -w 02:00:00 --gpu mp -# k1e0_T1500
  ./mfc.sh run cases/kestel/kestel_tier1_eps0/T2000_eps0/case.py -c tuo -t pre_process simulation \
      -e batch -p pbatch -N 4 -n 4 -w 02:00:00 --gpu mp -# k1e0_T2000
  ./mfc.sh run cases/kestel/kestel_tier1_eps0/T2500_eps0/case.py -c tuo -t pre_process simulation \
      -e batch -p pbatch -N 4 -n 4 -w 02:00:00 --gpu mp -# k1e0_T2500
These use the Bradley surface file, so if the last build was T1500_LB (Libby & Blake),
expect a chemistry rebuild before the first job is submitted.

Restart (12-19: T1500/T2000 timed out on pdebug). case.py takes --n_start N after "--":
  N = last complete save, i.e. the highest k with restart_data/lustre_k.dat AND ib_state_k.dat.
  ./mfc.sh run cases/kestel/kestel_tier1_eps0/T1500_eps0/case.py -c tuo -t simulation --case-optimization -j 8 \
      -e batch -p pdebug -N 4 -n 4 -w 01:00:00 --gpu mp -# k1e0_T1500_r -- --n_start N
Simulation only (no pre_process). The resumed run writes D/ib_heat_n<N>.dat and D/ib_forces_n<N>.dat;
the original D/ib_heat.dat is kept (drop its rows after save N's time when stitching).
