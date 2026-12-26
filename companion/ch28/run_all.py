"""Run every Chapter 28 program in order."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["p_orbit", "p_stopping", "p_yield", "h_b", "p_examples", "p_figdata", "p_gen", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        path = os.path.join(HERE, name + ".py")
        if not os.path.exists(path):
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(path, run_name="__main__")
