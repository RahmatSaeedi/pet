"""Run every Chapter 19 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lessons_b", "lessons_cd", "lessons_e", "lessons_f", "lessons_g", "lessons_v5",
         "examples", "deliverables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
