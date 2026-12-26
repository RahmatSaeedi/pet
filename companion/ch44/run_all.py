"""Run every Chapter 44 program in order (outputs, tables, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_process", "l_sample", "l_task", "l_link", "l_robust", "l_anthro", "l_joint",
         "l_reach", "l_sight", "l_alarm", "l_way", "l_access", "l_decon", "l_decay",
         "l_select", "l_corner", "l_lift", "l_dose", "l_envelope", "l_life",
         "l_burst", "l_drill", "l_more", "l_fitts", "we1", "we2", "we3", "handover", "figures", "gen_tables", "exercises",
         "ds7_site", "ds7_campus", "ds7_cdr", "ds7_fig"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
