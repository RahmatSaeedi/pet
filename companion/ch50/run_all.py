"""Run every Chapter 50 program (each module's __main__) and rewrite expected/."""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
for mod in ("l_c", "l_d", "l_e", "l_f", "l_g", "l_h", "l_p", "l_q", "we", "checks", "handover", "gen_tables", "exercises"):
    runpy.run_path(os.path.join(HERE, mod + ".py"), run_name="__main__")
print("ch50 run_all: ok")
