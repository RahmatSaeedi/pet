"""Run every Chapter 42 program in order (outputs, CSVs, tables, hand-over, exercises)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_counts", "l_poisson", "l_shaking", "l_gr", "l_trunc", "l_gmpe", "l_geom", "l_hand", "l_hazint", "l_curve", "l_uhs", "l_risk",
         "l_gumbel", "l_fit", "l_spread", "l_extrap", "l_wind", "l_aircraft", "l_explosion", "l_met", "l_screen", "l_data",
         "l_mcda", "we1", "we2", "we3", "we4", "we5", "we6", "we7", "we8", "figdata", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
