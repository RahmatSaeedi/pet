"""Run every Chapter 59 program in order.  The lessons write expected/v_*.json, which the examples, the checks, the hand-over,
the tables, the figure data and the exercises read."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_wall", "l_air", "l_water", "l_conc", "l_line", "l_photon", "l_svc", "l_inst", "l_puzzle", "we", "checks", "handover", "gen_tables", "fig_data", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "tools"))
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
