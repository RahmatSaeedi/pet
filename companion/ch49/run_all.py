"""Run every Chapter 49 program (each module's __main__) and rewrite expected/ and the generated fragments."""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
for mod in ("s49_a", "s49_c", "s49_d", "s49_e", "s49_f", "s49_g", "s49_h", "s49_b", "we", "checks", "handover", "gen_tables", "exercises"):
    runpy.run_path(os.path.join(HERE, mod + ".py"), run_name="__main__")
print("ch49 run_all: ok")
