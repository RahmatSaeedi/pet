"""Run every Chapter 55 program in order.  checks writes checks.json, which handover and gen_tables read."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["checks", "we", "handover", "gen_tables", "exercises"]      # checks runs lessons and puzzle

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
