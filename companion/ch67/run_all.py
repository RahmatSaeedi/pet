r"""Run every Chapter 67 program in order (puzzle, lessons, examples, checks, hand-over, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_puzzle", "l_firm", "l_grade", "l_two", "l_power", "l_calendar", "l_cover", "l_learn", "l_assure", "l_relay",
         "we", "checks", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
