"""Run every Chapter 57 program in order (outputs, checks, hand-over, tables, exercises).
Not run here: wall_mc.py, hole_mc.py and body_mc.py (minutes to tens of minutes each); their results are kept in expected/*.json."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c", "l_d", "fig_pen", "l_e", "l_f", "l_g", "l_h", "l_i", "puzzle", "wall_scatter", "l_extra", "figdata", "we", "checks", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
