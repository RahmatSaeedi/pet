"""Run every Chapter 1 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lessons", "story_decay", "figures", "tracers", "we1_demand", "we2_batches", "we3_eob", "we4_overfill",
         "we5_mc", "we6_constraints", "we7_yield", "we8_calibration",
         "we9_tornado", "we10_decision", "we11_records", "beam_day", "queue", "queue_day",
         "daily_peak", "day_timeline",
         "scenarios",
         "deliverables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
