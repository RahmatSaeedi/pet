"""Run every Chapter 22 program in order (dh_core first: the others read its
plot data and decay-heat groups). About 10 minutes."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAMS = ["dh_core", "lessons_b", "l_validate", "lessons_c", "l_ch23", "lessons_d",
            "lessons_e", "lessons_f", "lessons_g", "lessons_h",
            "we1_decay", "we2_pool", "we3_coast", "we4_ncloop", "we5_storage",
            "we6_yieldunc", "we7_lof", "we8_reversal", "we9_record",
            "figdata_v5", "deliverables", "exercises"]

env = dict(os.environ, PYTHONIOENCODING="utf-8")
for p in PROGRAMS:
    path = os.path.join(HERE, p + ".py")
    if not os.path.exists(path):
        print(f"skip {p} (not written)")
        continue
    print(f"== {p}", flush=True)
    res = subprocess.run([sys.executable, path], cwd=HERE, env=env,
                         stdout=subprocess.DEVNULL)
    if res.returncode != 0:
        sys.exit(f"{p} failed with exit code {res.returncode}")
print("all Chapter 22 programs ran")
