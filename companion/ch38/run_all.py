"""Run every Chapter 38 program in order (outputs, CSVs, tables, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_prob", "l_reliab", "l_models", "l_avail", "l_standby", "l_optimum",
         "l_blocks", "l_redund", "l_ccf", "l_ftbuild", "l_cutsets", "l_quant",
         "l_ie", "l_et", "l_link", "l_hra", "l_bayes", "l_uncert", "l_import", "l_depend",
         "l_trunc", "l_scope", "l_puzzle", "l_twotrain", "l_zero", "l_betadata", "we1", "we2", "we3", "we4", "we5", "we6", "we7",
         "we8", "figdata", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
