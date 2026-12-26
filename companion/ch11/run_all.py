"""Run every Chapter 11 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_units", "l_speeds", "l_thin", "l_twobox", "l_importance",
         "we1_selfadjoint", "l_reflected", "l_discrete", "l_linearity", "l_stationary",
         "we2_centre_edge", "we5_hrr_model", "l_terms", "l_xs", "l_tilt",
         "l_danger", "l_detector", "we3_targets", "we4_mc", "we6_rods",
         "l_scurve", "we7_positions", "we13_campaign", "we8_displacement",
         "l_sites", "l_causes", "l_transport",
         "we10_compensation", "we9_record", "we11_onegroup",
         "we12_crosscheck", "l_sensitivity", "figs_v5", "fig_map", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
