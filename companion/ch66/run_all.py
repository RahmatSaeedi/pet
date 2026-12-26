"""Run every Chapter 66 program in order (outputs, checks, hand-over, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_ram", "l_chain", "l_policy", "l_rcm", "l_fmea", "l_cm", "l_spares", "l_obsol", "l_ageing", "l_prog",
         "l_comp", "l_decay", "l_data", "l_sched", "l_quarter", "l_flat", "l_order", "l_renew", "l_ten", "l_warn",
         "l_best", "l_limits", "l_people", "we", "checks", "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
