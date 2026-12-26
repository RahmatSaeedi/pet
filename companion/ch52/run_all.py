"""Run every Chapter 52 program in order (lessons in include order, worked
examples, figure data, checks, hand-over, generated tables, exercises).
Order matters: gen_tables reads checks (valid.json) and the hand-over;
exercises read the model only.  Run from the project root:
    python -X utf8 companion/ch52/run_all.py"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_ac", "l_power", "l_three", "l_pu", "l_xfmr", "l_prot", "l_load", "l_pumps",
         "l_cable", "l_sc", "l_earth", "l_diesel", "l_night", "l_hand", "l_loss", "l_ups", "l_batt",
         "l_harm", "l_pq", "l_rbd", "l_markov", "l_campus", "l_timeline",
         "we1", "we2", "we3", "we4", "we5", "we6", "figures", "checks", "handover",
         "gen_tables", "exercises"]

if __name__ == "__main__":
    only = sys.argv[1:]
    for name in ORDER:
        if only and name not in only:
            continue
        path = os.path.join(HERE, name + ".py")
        if not os.path.exists(path):
            print(f"--- {name} (not written yet)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        # every module of this chapter is imported by bare name (common, model,
        # handover): this folder must come first on the path each time
        sys.path.insert(0, HERE)
        for k in ("common", "model", "night", "handover", "checks"):
            sys.modules.pop(k, None)
        runpy.run_path(path, run_name="__main__")
