Tier 1 validation cases (Kestel thesis Table 3.3)
Built from Tom's kestel001/case.py. Only these lines differ:
  Re_target = 10, points.in diameter = 2.0e-4 m (200 um)
  Dry air per Kestel Table 3.7: Y_N2 0.767, Y_O2 0.232, Y_H2O 0.001
  T_inf = 1500 / 2000 / 2500 K, Twall (initial layer only) = 1700 / 2100 / 2600 K
  Tstar = 20 (about 3 gas diffusion times), 1 field frame per Tstar
  ib_force_wrt = T (drag history; same stride 1 as ib_heat)
  Sphere nudged off the grid symmetry planes by (dx/3, dx/5, dx/7) = (3.33, 2.00, 1.43) um, as in the res runs
Unchanged: thermal_bc 2, emissivity 1, T_rad = T_inf, low_Mach 2,
20 cells per D, domain -5D..10D x +-6D x +-6D (300 x 240 x 240 = 17.3 M cells).

Inflow from Cantera (our gas mechanism) at T_inf, 1 atm:
  1500 K: U = 11.90 m/s, Mach 0.016, ~51k steps
  2000 K: U = 19.12 m/s, Mach 0.022, ~37k steps
  2500 K: U = 27.60 m/s, Mach 0.029, ~29k steps
Target carbon flux: 0.141 / 0.227 / 0.272 kg m^-2 s^-1
