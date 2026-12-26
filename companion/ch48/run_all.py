"""Run every Chapter 48 lesson program (each module's __main__) and rewrite expected/."""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
for mod in ("l_a", "l_c", "l_d", "l_e", "l_f", "l_g", "l_h", "we", "checks", "handover", "exercises", "gen_tables"):
    runpy.run_path(os.path.join(HERE, mod + ".py"), run_name="__main__")
print("ch48 run_all: ok")
