"""Run every Chapter 63 program in order (puzzle, lessons, examples, checks, hand-over, figures, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_puzzle", "l_review", "l_verify", "l_config", "l_graph", "l_models", "we", "checks", "handover", "figdata",
         "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
