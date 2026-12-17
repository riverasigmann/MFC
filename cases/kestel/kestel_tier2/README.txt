Tier 2 validation cases: Reynolds number (Kestel thesis Sec. 3.3, Fig. 3.13a p. 56)
Same as Tier 1 (kestel_tier1/T*) except:
  Re = 50 or 100; t* = 100 (Re 50) or 200 (Re 100), the same physical time as Tier 1;
  20 field saves per run. Drag and surface history every step, sphere nudged off-centre.
Case          U (m/s)  Mach   Kestel flux (Fig. 3.13a, read off, +-0.01; +-0.02 at 1500 K)
Re50_T1500     59.5   0.079   0.25
Re50_T2000     95.6   0.111   0.36
Re50_T2500    138.0   0.143   0.43
Re100_T1500   119.0   0.158   0.30
Re100_T2000   191.2   0.221   0.455
Re100_T2500   276.1   0.286   0.545
Check also Eq. 3.13 (p. 57): flux(Re)/flux(Re=10) ~ 1.60 (Re 50) and 2.05 (Re 100) when diffusion controlled.
Grid stays at 20 cells/D: thin for Re 100 boundary layers (~4 cells); flag before quoting Re 100.
