"""Run every Chapter 33 program in order.  buildup_runs.py and wall_runs.py are
HEAVY (minutes) and keep their caches unless called with --refresh, so they are
part of the order only in their cheap (report-only) mode.  Order matters: checks and
gen_tables read the lesson programs' results; handover before gen_tables."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["buildup_runs", "wall_runs", "l_puzzle", "l_history", "l_narrow", "l_klein", "l_buildup", "l_kernel",
         "l_neutron", "l_glass", "l_slab", "l_layers", "l_duct", "l_sky", "l_vr",
         "l_gpdegeneracy", "l_materials", "l_dose", "l_uncert", "l_voids", "l_order",
         "checks", "figdata", "we1_point", "we2_line", "we3_removal",
         "we4_duct", "we5_sky", "we6_glass", "we7_capture", "we8_slab",
         "we9_kernel23", "we10_vr", "we11_record", "handover",
         "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    sys.argv = [sys.argv[0]]
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
