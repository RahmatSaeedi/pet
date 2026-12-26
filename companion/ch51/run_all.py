"""Run every Chapter 51 program in order (outputs, checks, hand-over, tables, exercises).
The order matters: the lesson programs publish values to expected/valid.json, and
checks, handover, gen_tables and exercises read them."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_cd", "l_e", "l_f", "l_g", "l_g2", "l_h", "l_i", "l_trace", "l_a_puzzle", "l_a_random", "l_g_time", "l_hand", "figdata",
         "we1", "we2", "we3", "we4", "we5", "we6", "checks", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
