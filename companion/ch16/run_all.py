"""Run every Chapter 16 program in order (outputs, CSVs, generated fragments).

    python companion/ch16/run_all.py          (about six minutes)
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["p_data", "p_lattice", "we2_cell", "p_mc", "we1_sqrtn", "we5_trap",
         "we10_entropy", "p_nodal", "we4_fd", "we9_twonode", "p_trust", "we7_doppler",
         "l_puzzle", "l_figs", "l_checks", "deliverables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
