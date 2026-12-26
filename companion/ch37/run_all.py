"""Run every Chapter 37 program in order (about 30 minutes; l_bepu and
l_cliff are the long ones). handover reads l_bepu's output, so it comes
after it; exercises last."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAMS = ["l_pie", "l_ria", "l_hot", "l_conserv", "l_cliff", "l_lof",
            "l_loca", "l_sink",
            "l_wilks", "l_bepu", "we1_ria", "we2_lof", "we3_drain", "we4_sfc",
            "we5_wilks", "we6_dry", "we7_sink", "we8_ext", "handover",
            "figdata", "valid", "exercises"]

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
print("all Chapter 37 programs ran")
