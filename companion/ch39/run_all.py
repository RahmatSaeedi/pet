"""Run every Chapter 39 program in order.  inventory.py is the slow step
(about 90 s: the 923-nuclide history) and writes the CSV the others read.
Order matters: lesson programs and worked examples first, then handover,
figdata, gen_tables (reads expected/*.txt) and exercises."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["inventory", "cloud", "l_a_puzzle",
         "l_c1_chain", "l_c2_inventory", "l_c3_decay", "l_d1_barriers", "l_d2_fractions",
         "l_d3_chem", "l_d4_confine", "l_d5_filter", "l_e_ar41", "l_f1_advdiff", "l_f2_walk",
         "l_f3_plume", "l_f4_sigma", "l_f5_read", "l_g1_rise", "l_g2_wake", "l_g3_deposit",
         "l_g4_lid", "l_h1_puff", "l_h2_sector", "l_i1_inhal", "l_i2_cloud", "l_i3_ground", "l_i4_total", "l_j1_monitor", "l_j2_uncert",
         "we1_ar41", "we2_rise", "we3_class", "we4_rose", "we5_chain", "we6_paths", "we7_record", "we8_cyclotron",
         "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    sys.argv = [sys.argv[0]]
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
