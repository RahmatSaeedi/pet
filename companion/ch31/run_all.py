"""Run every Chapter 31 program in order (outputs, tables, checks, hand-over,
exercises). Order matters: gen_tables reads the expected files of checks and
we_k0, handover reads the lesson programs, exercises last."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_relative", "l_c_k0", "l_c_conv", "l_c_budget", "l_d_doping",
         "l_e_image", "l_g_alloc", "l_g_lp", "l_h_extra", "l_gen_old", "puzzle", "we_k0", "we1_relative", "we2_ntd",
         "we3_image", "we4_alloc", "we6_record", "we7_interf", "we8_self", "checks", "gen_tables", "figs",
         "handover", "exercises", "ds4_prod", "ds4_basis", "ds4_ledger"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
