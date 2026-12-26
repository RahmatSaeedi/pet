"""Run every Chapter 34 program in order (lessons, examples, checks, tables,
exercises). Order matters: the transmission curve of l_barrier is read by the
others; the hand-over comes before the tables. The curve and the patient runs are
kept; l_barrier.py --refresh repeats the curve (minutes)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_source", "l_barrier", "l_gate", "l_suite", "l_vault", "l_hot", "l_stack",
         "figdata", "we1_uptake", "we2_throughput", "we3_vault", "we4_dispense", "we5_transport",
         "we6_waste", "we7_scanroom", "l_laminate", "l_maze", "l_roof", "l_hotlab", "l_chain", "l_choice", "we13_ex", "we17_ex", "we10_tornado", "we11_twosrc", "we12_mass", "we9_record", "checks", "handover",
         "gen_tables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    sys.argv = [sys.argv[0]]
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
