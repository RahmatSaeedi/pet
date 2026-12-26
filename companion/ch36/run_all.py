"""Run every Chapter 36 program in order (lessons, examples, checks, tables,
hand-over, exercises). Order matters: l_d_index and the hand-over import
lesson programs; gen_tables reads checks.json; exercises last."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_objective", "l_c_functions", "l_c_hazard", "l_d_graded",
         "l_d_index", "l_e_did", "l_e_states", "l_e_dec", "l_e_second", "l_e_compare", "l_f_class",
         "l_f_single", "l_f_redundancy", "l_f_passive", "l_f_selflimit",
         "l_g_analysis", "l_g_margin", "l_h_culture", "l_h_surveil",
         "we1_functions", "we2_class", "we3_graded", "we4_water", "we4_lines",
         "we5_stuck", "we6_ccf", "we7_grace", "we8_feedback",
         "checks", "gen_tables", "figdata", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
