"""Run every Chapter 45 program in order (outputs, tables, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_coin", "l_factor", "l_combo", "l_free", "l_forced", "l_duhamel", "l_spec", "l_damp_spec", "l_duct",
         "l_mdof", "l_modal", "l_comb", "l_damp", "l_ssi", "l_cat", "l_isrs", "l_tuned", "l_anchor", "l_qual",
         "l_step", "l_story", "l_boxes", "l_soil2", "l_why", "l_valid",
         "we1", "we2", "we3", "we4", "we5", "we6", "we7", "we8", "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
