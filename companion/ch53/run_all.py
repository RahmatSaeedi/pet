"""Run every Chapter 53 program in order (outputs, tables, hand-over, exercises).
The order matters: the lesson programs publish values to expected/valid.json,
and handover, gen_tables and exercises read them."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_loop", "l_resp", "l_sfc", "l_vote", "l_spur", "l_test", "l_shared", "l_ccf", "l_split",
         "l_setpoint", "l_agree", "l_robust", "l_sw", "l_data", "l_gov", "l_more",
         "we1", "we2", "we3", "we4", "we5", "we6", "we7", "figures", "checks", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
