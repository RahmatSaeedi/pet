"""Run every Chapter 27 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_rate", "l_chain", "l_yields", "l_sixday", "l_ng", "l_demand",
         "l_capacity", "l_ladder", "puzzle", "l_common", "l_heu", "l_history", "l_waste", "l_safeg",
         "we1_activity", "we2_eob", "we3_demand", "we4_ng", "we5_chain",
         "we6_world", "we7_heu", "we8_waste", "l_fragile", "figdata",
         "we9_record", "we10_outage", "handover", "p_gen", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
