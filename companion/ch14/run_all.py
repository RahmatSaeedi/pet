"""Run every Chapter 14 program in order (outputs, CSVs, generated fragments).

Not in the list: l_xe3d (three-dimensional xenon, about five minutes). Run it
by hand before this file when its inputs change; l_xemc.py and handover.py read
its output.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_burnup", "l_depletion", "l_chain", "l_numerics", "l_products",
         "l_xenon", "l_worth", "l_coreworth", "l_samarium", "l_transients", "l_kinf",
         "l_core", "l_cycle", "l_burnable", "l_planning", "figures_v5", "l_steps",
         "we1_xenon", "we2_peak", "we3_cycle", "we4_outage", "we5_elements",
         "we6_cost", "we7_power", "we8_deplete", "we9_lrm", "we10_burnable",
         "we11_record", "l_xemc", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
