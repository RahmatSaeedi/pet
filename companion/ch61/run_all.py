"""Run every Chapter 61 program in order.  shell_mc and robust take about a minute each; --quick leaves both out.
The design studio (ds10, ds10_day, ds10_turn, its tables and figures) runs only with --studio."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["shell_mc", "puzzle", "robust", "lessons", "we", "checks", "figdata", "ds10", "ds10_day", "ds10_turn", "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    skip = {"shell_mc", "robust"} if "--quick" in sys.argv else set()
    skip |= set() if "--studio" in sys.argv else {"ds10", "ds10_day", "ds10_turn"}
    for name in ORDER:
        if name not in skip:
            print(f"--- {name}", flush=True)
            try:
                runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
            except SystemExit as e:
                if e.code:
                    raise
