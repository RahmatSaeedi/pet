"""Run every Chapter 46 program in order (lessons, examples, checks, hand-over,
tables, exercises).  Order matters: gen_tables reads checks.json and the
hand-over; exercises read the model only."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_hydro", "l_liner", "l_housner", "l_conduction", "l_heating", "l_effects",
         "l_hdc", "l_crack", "l_hydration", "l_extra", "l_vaultwall", "l_lessons", "we", "checks", "handover", "gen_tables",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        # common.py puts the Chapter 33 folder in front of this one; the
        # modules named handover/model must be this chapter's own
        sys.path.insert(0, HERE)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
