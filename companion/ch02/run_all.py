"""Run every Chapter 2 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["nuclides", "photons", "quanta", "deadtime", "axial", "response", "noise",
         "gain", "sleeves", "dosebound", "we1_resolution", "we2_necr", "we3_tof",
         "we4_lafov", "we5_dose", "we6_randoms", "we7_suv", "we8_rc",
         "we9_fit", "we10_photons", "we11_crystal", "we12_decision",
         "scanners", "imaging", "journey", "figures", "deliverables",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
