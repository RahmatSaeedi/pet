"""Run every Chapter 18 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_reactions", "l_gas", "l_counters", "l_fission", "l_current", "l_campbell",
         "l_spnd", "l_ranges", "l_net", "l_limits", "l_deadtime", "l_chain",
         "l_corrections", "l_selection", "l_cdratio", "l_unfold", "l_mapping", "l_trap",
         "l_gamma", "l_budget", "l_correlation", "l_figures", "we1_gold", "we2_cdratio", "we3_spnd",
         "we4_deadtime", "we5_counttime", "we6_unfold", "we7_map", "we8_ranges",
         "we9_chamber", "we10_budget", "we11_calorimeter", "we12_record", "exercises",
         # design studio DS-II (CDR section 2): reads Chapters 6-18 by name
         "ds2_positions", "ds2_budget", "ds2_kinetics", "ds2_cycle",
         "ds2_confidence", "ds2_inputs", "ds2_cdr"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
