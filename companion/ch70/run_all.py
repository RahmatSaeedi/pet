r"""Run the short programs of Chapter 70 in order.  The two long ones (rerun.py, reads.py) are run by hand; their results are
kept in expected/rerun.json and expected/reads.json, and checks.py stops when the studios have moved since."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_chain", "l_worked", "checks", "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
