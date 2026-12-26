"""Run every Chapter 26 program in order (about 25 minutes on a free machine).

    python companion/ch26/run_all.py
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAMS = ["l_return", "l_positions", "l_thermal", "l_resonance", "l_depression", "l_puzzle", "l_pneumatic",
            "l_screen", "l_finite", "l_compact", "l_wall", "l_capacity", "l_figures", "we_examples", "we7_monitor", "handover", "exercises"]

for name in PROGRAMS:
    path = os.path.join(HERE, name + ".py")
    if not os.path.exists(path):
        continue
    print("running", name)
    subprocess.run([sys.executable, path], check=True, cwd=os.path.dirname(os.path.dirname(HERE)))
