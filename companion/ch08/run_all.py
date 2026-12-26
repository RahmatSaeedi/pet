"""Run every Chapter 8 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lessons", "kinematics", "hydrogen", "placzek", "balance", "moderators", "age_curves", "nonleak",
         "resonance_shape", "ieff_curve", "resonance_shares", "mixture_scan",
         "mg_buckling", "epi_shape", "we1_age", "we2_resonance", "we3_collapse",
         "we4_fourgroup", "we5_mc", "age_tail", "we6_nonleakage", "we7_doppler", "we8_epithermal",
         "we9_weighting", "we10_record", "story", "figdata", "leak_mc", "bare_core", "examples_v5", "deliverables", "exercises"]

if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
