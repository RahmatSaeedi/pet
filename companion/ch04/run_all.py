"""Run every Chapter 4 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lessons", "figures", "we1_mo_tc", "we2_ga_day", "we3_sr_rb", "we4_life",
         "we5_chain3", "we6_feeding", "we7_label", "we8_sr85", "we9_numerics",
         "we10_theranostic", "we11_storage", "we12_replacement", "we13_decision",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
