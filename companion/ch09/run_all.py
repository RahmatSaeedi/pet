"""Run every Chapter 9 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["thermal_spectrum", "missing", "lessons", "cell", "eta", "thermal_cell", "resint", "nr_wr", "escape", "we6_dancoff", "we5_selfshield",
         "fission_split", "six_factor", "sensitivity", "lumping", "we1_kinf", "we2_futil", "we3_enrichment",
         "we4_moderation", "moderation_slope", "we7_inventory", "we8_homog", "we9_loading",
         "we10_doppler", "conversion", "burnup", "we11_record", "we12_control", "we13_uncertainty", "story", "exercises"]

if __name__ == "__main__":
    for name in ORDER:
        # A program that loads another chapter's model may leave that chapter's
        # folder first on the path; "import lessons" must find this chapter's.
        sys.path.insert(0, HERE)
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
