"""Run every Chapter 30 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_chain", "l_c_response", "l_c_geometry", "l_c_limits",
         "l_d_spectrum", "l_d_resolution", "l_d_peak", "l_d_efficiency",
         "l_d_summing", "l_d_activity", "l_e_blank", "l_e_mda", "l_e_window",
         "l_f_three", "l_f_fit", "l_f_residual", "l_g_purity", "l_g_growth",
         "l_h_model", "l_h_dcbudget", "l_h_hpge", "l_h_report", "puzzle",
         "figs", "we6_geometry", "we_all", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
