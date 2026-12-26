"""Run every Chapter 43 program in order (lessons, examples, checks, tables,
hand-over, exercises). Order matters: gen_tables reads checks.json,
handover reads lesson programs, exercises last."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c1_overlay", "l_c2_areas", "l_c3_boundary", "l_c4_campus",
         "l_d1_gmp", "l_d2_cascade", "l_d3_door", "l_e1_flows", "l_e2_adjacency",
         "l_e3_search", "l_f1_crossings", "l_f2_unavoidable", "l_f3_pareto",
         "l_g1_gates", "l_g2_delivery", "l_h1_space", "l_h2_demand", "l_h3_options",
         "l_i1_security", "l_flat", "l_dept", "l_extra", "l_more", "we1_toyqap", "we2_space", "we3_traffic", "we4_staging",
         "checks", "gen_tables", "handover", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
