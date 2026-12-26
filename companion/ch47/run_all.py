"""Run every Chapter 47 program in order (outputs, tables, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_profile", "l_c_tests", "l_c_char", "l_d_eff", "l_d_mc", "l_d_dist",
         "l_e_nq", "l_e_nc", "l_e_ngamma", "l_e_terz", "l_f_imm", "l_f_cons",
         "l_f_time", "l_f_diff", "l_g_uplift", "l_g_seep", "l_g_dewat", "l_g_path",
         "l_h_rain", "l_h_pipe", "l_h_store", "l_h_seg", "l_h_hold", "l_i_wheel",
         "l_i_slab", "l_j_fire", "l_j_gate", "we1", "we2", "we3", "we4",
         "l_g_night", "l_g_random", "l_g_backfill", "l_e_fieldtest", "l_lessons",
         "handover", "figures", "gen_tables", "exercises",
         "ds8_levels", "ds8_pool", "ds8_found", "ds8_cdr"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
