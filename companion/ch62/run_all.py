"""Run every Chapter 62 program in order (outputs, checks, hand-over, tables, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_chain", "l_stoch", "l_contract", "l_vdata", "l_bids", "l_supplier", "l_interface",
         "l_spares", "l_puzzle", "l_shape", "l_firm", "we", "checks", "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
