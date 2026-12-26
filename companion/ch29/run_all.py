"""Run every Chapter 29 program in order."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l29b", "l29c", "l29d", "l29f", "thermal", "l29g", "c29ex", "l29h",
         "l29i",
         "deliverables", "checks", "exercises", "figdata", "p_gen"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
