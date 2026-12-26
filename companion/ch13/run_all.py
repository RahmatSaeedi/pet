"""Run every Chapter 13 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_recap", "coeff_tables", "l_spectrum", "l_absorbers", "void", "thermal_params",
         "power_coeff", "we2_step", "ha_approach", "l_stiff", "l_linear", "zpt_limits",
         "we1_bode", "closed_loop", "l_poles", "l_arrival", "hb_lags", "we8_stability", "we3_nf",
         "we4_spert", "we5_slow", "we6_fast", "l_nf_limits", "l_late", "we7_basis", "we9_xenon",
         "we10_sens", "we11_record", "l_target", "l_secondway", "l_figures", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
