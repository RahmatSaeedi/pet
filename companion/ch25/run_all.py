"""Run every Chapter 25 program in order (outputs, CSVs, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_b_rate", "l_b_sat", "l_c_target", "l_c_coupled", "l_c_regimes",
         "l_c_cycles", "l_c_puzzle", "l_d_chain", "l_d_branch", "l_e_sa", "l_e_enrich", "l_e_published",
         "l_f_isomer", "l_f_trace", "l_g_opt", "l_g_trade", "l_g_sens", "l_i_mo99",
         "l_g_sched", "l_lu_compare", "figures", "we1_lu_direct", "we2_lu_indirect", "we3_cu64",
         "we4_i131", "we5_cycle", "we6_trace", "we9_record", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
