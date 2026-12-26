"""Run every Chapter 40 program in order. The counts of the book's own files are
read from snapshot.json (written by snapshot.py, run by hand once per edition)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["wall", "lessons", "we1_sarmap", "we2_jurisdiction", "we3_ledger", "we4_chain",
         "we5_editions", "we6_psr", "we7_changes", "checks", "figdata", "gen_tables",
         "handover", "exercises", "ds6_pie", "ds6_analysis", "ds6_sar"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
