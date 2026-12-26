r"""Run every Chapter 65 program in order (lessons, examples, checks, hand-over, tables, exercises).
Order matters: checks.json and handover.json are read by gen_tables, exercises last."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_stage", "l_cover", "l_demo", "l_net", "l_open", "l_ready", "l_vial", "l_play", "l_byhand", "we", "checks",
         "handover", "figdata", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
