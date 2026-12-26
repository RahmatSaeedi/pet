"""Run every Chapter 5 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["sa_table", "sa_decay", "theta0", "occupancy", "kofn", "scales",
         "dirichlet_check", "ahp_small", "money", "lcod_curve", "ccf_table", "we1_radius", "we2_reliability",
         "we5_lcod", "we3_mcda", "we4_sa_mass", "ga68_routes", "we7_route_record",
         "supply_concentration", "ahp", "network",
         "we8_lu177", "we9_risk", "mtbf", "we10_staged", "we11_mcda_mc", "we12_lost_scan", "double_count", "agents_ratio",
         "we13_backup", "we14_records", "cost_breakdown", "air", "ds1",
         "lessons", "examples", "figures", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
