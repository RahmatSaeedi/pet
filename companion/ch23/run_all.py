"""Run every Chapter 23 program in order (outputs, CSVs, generated fragments).
The two Monte Carlo programs, photon_mc.py (about half an hour on 30 cores) and
neutron_mc.py (two minutes), are not run here: their results are kept in data/."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_energy", "l_capture", "l_delayed", "l_delayed_sum", "l_deposit", "l_core", "l_neutron",
         "l_photon_mc", "l_compare", "l_source", "l_conduction", "l_gap", "l_cooling", "l_transient", "l_screening",
         "l_puzzle", "we_examples", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
