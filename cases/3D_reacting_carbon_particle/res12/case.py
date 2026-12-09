#!/usr/bin/env python3
"""
Grid study of ../case.py at 12 cells per diameter, otherwise its defaults (60 flow-through times). The output lands in this folder.
Options after -- still apply and override these.

    ./mfc.sh run cases/3D_reacting_carbon_particle/res12/case.py -c tuo -t pre_process simulation -n 4 --gpu mp                                            # pdebug: flux alloc -N 1 -q pdebug -t 60m
"""

import os
import runpy
import sys

sys.argv[1:1] = ["--cells_per_D", "12"]
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "case.py"), run_name="__main__")
