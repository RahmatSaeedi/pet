"""Run every Chapter 12 program in order (outputs, CSVs, generated fragments).

    python companion/ch12/run_all.py
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_precursors", "l_groups", "l_spectra", "l_lifetime", "l_units",
         "l_beta_mix", "l_beta_eff", "l_factors", "l_space", "l_onegroup", "l_inhour_roots",
         "l_period", "l_period_inst", "l_pja", "l_ramp", "l_negative", "l_source", "l_photoneutron", "l_stiffness", "l_bench", "l_story",
         "lessons",
         "we1_periods", "we2_jump", "we3_inhour", "we4_ramp", "we5_negative",
         "we6_fast_ramp", "we7_period_meas", "we8_verify", "we9_beta_eff",
         "we10_inverse", "we11_target", "we12_record", "deliverables",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    os.chdir(os.path.dirname(os.path.dirname(HERE)))
    for name in ORDER:
        path = os.path.join(HERE, name + ".py")
        if not os.path.exists(path):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(path, run_name="__main__")
