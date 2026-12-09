#!/usr/bin/env python3
"""
Smoke test of ../case.py: 5 flow-through times at its defaults, 5 saves. The output (D/, silo files) lands in this folder.
Options after -- still apply and override these (e.g. -- --thermal_bc 1).

    ./mfc.sh run cases/3D_reacting_carbon_particle/smoke_test/case.py -c tuo -t pre_process simulation -n 1 --gpu mp
"""

import os
import runpy
import sys

sys.argv[1:1] = ["--tstar", "5", "--frames", "5"]
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "case.py"), run_name="__main__")
