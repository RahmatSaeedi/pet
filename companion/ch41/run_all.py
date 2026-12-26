"""Run every Chapter 41 program in order (lessons, examples, checks, tables, hand-over,
exercises). Order matters: checks reads the lesson modules, gen_tables reads checks.json,
handover reads the lessons and the first example, exercises last.

snapshot.py is NOT in the list on purpose: it freezes the counts of the book's own files
(snapshot.json) and is run only when the author wants the snapshot refreshed, together with
a full re-run and an update of the counts quoted in the text (U-406)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_phases", "l_c_inputs", "l_c_basis", "l_d_class", "l_d_seismic", "l_d_codes",
         "l_e_vmodel", "l_e_escape", "l_e_req", "l_e_trace", "l_e_margin",
         "l_f_bim", "l_f_interfaces", "l_f_review", "l_f_capture", "l_f_estimate",
         "we1_decomp", "we2_classify", "we3_estimate", "we4_n2",
         "checks", "gen_tables", "handover",
         "l_wall", "l_quake", "l_small", "figdata", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
