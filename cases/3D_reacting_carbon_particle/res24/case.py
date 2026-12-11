#!/usr/bin/env python3
"""
Grid study of ../case.py at 24 cells per diameter, run to t U / D = 20 with 20 saves (res12 was steady by 5). The output lands in this folder.
Options after -- still apply and override these.

    flux alloc -N 8 -q pdebug -t 60m
    ./mfc.sh run cases/3D_reacting_carbon_particle/res24/case.py -c tuo -t pre_process simulation -n 32 --gpu mp
"""

import os
import runpy
import sys

sys.argv[1:1] = ["--cells_per_D", "24", "--tstar", "20", "--frames", "20"]
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "case.py"), run_name="__main__")
