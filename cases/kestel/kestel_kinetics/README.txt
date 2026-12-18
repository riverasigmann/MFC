Kestel surface kinetics vs MFC Bradley (Tom's suggestion, 12-18)

carbon_surface_kestel_libbyblake_11species.yaml (in T1500_LB/)
  Kestel thesis Table 3.1, Libby & Blake (his standard set, used for Table 3.3):
    R1 2C + O2  -> 2CO     A 3.007e5 m/s,    n 0, E 149.37 kJ/mol
    R2  C + CO2 -> 2CO     A 4.605 m/(s K),  n 1, E 175.1  kJ/mol
    R3  C + H2O -> CO + H2 A 11.25 m/(s K),  n 1, E 175.1  kJ/mol
  First order in the gas reactant, rate of progress = k [X]_s. Same layout as
  the Bradley file (same gas species, graphite, phase name carbon_surface).
  No O/OH radical surface reactions (Kestel has none; Bradley has two).
  Convention: k is the progress rate of 2C + O2 -> 2CO (O2 consumed = k[O2]),
  following Kestel Eq. 3.7 and the Fig. 3.16a label.
  Passes MFC's surface codegen (toolchain/mfc/thermochem/surface.py).

compare_surface_kinetics.py -> surface_kinetics_comparison.png / .txt
  python3 compare_surface_kinetics.py T1500_LB/carbon_surface_kestel_libbyblake_11species.yaml \
      ../kestel_tier1/T1500/carbon_surface_bradley_11species.yaml \
      ../kestel_tier1/T1500/carbon_gasphase_reduced_gri11.yaml .
  Carbon-basis k at Ts ~2000 K (our T1500 surface temperature), Bradley / Kestel:
    O2 88 / 76 m/s (1.2x, both Da ~10, diffusion limited)
    CO2 5.6 / 0.25 m/s (23x; Da 0.67 vs 0.03)
    H2O 5.6 / 0.60 m/s (9x; tiny with Y_H2O = 0.001)
  So at 1500 K the difference is the Boudouard reaction (plus Bradley's O/OH
  steps), not C + O2.

T1500_LB/  = kestel_tier1/T1500 with only surface_ctfile changed.
Run (from the MFC root, after source ./mfc.sh load -c t -m g):
  ./mfc.sh run cases/kestel/kestel_kinetics/T1500_LB/case.py -c tuo -t pre_process simulation \
      -e batch -p pbatch -N 4 -n 4 -w 06:00:00 --gpu mp -# k1_T1500_LB
The new surface mechanism changes the generated chemistry code, so expect a
rebuild before the job is submitted. Target: Kestel 0.141; Bradley run gave 0.185.
