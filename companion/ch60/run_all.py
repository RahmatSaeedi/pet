"""Run every Chapter 60 program in order (outputs, checks, hand-over, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_anchor", "l_rooms", "l_layout", "l_policy", "l_hot", "l_ops", "l_avail", "l_expand", "puzzle", "l_extra", "figdata", "we", "checks",
         "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
