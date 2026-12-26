"""Run every Chapter 24 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lessons_b", "lessons_c", "lessons_d", "lessons_e", "lessons_f",
         "lessons_g", "lessons_h", "lessons_i", "examples", "examples_gh",
         "lessons_j", "exercises",
         # design studio DS-III (report chapter 3): reads Chapters 19-24 by name
         "ds3_flow", "ds3_decay", "ds3_materials", "ds3_inputs", "ds3_ledger",
         "ds3_cdr"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
