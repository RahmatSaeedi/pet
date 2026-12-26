"""Run every Chapter 71 program in order (outputs, checks, hand-over, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_options", "l_reliab", "l_access", "l_weights", "l_cost", "l_value", "l_status", "l_puzzle", "l_lessons", "checks", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
