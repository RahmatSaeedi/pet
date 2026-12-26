"""Run every Chapter 56 program in order (outputs, checks, hand-over, tables, exercises, design studio)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["handover", "l_air", "l_pneu", "l_a_capsule", "l_gas", "l_lab", "l_crane", "l_a_puzzle", "l_a_random", "l_hand", "l_more", "we", "checks",
         "figdata", "gen_tables", "exercises"]
STUDIO = ["ds9_night", "ds9_turn", "ds9_cdr", "ds9_fig"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER + STUDIO:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
