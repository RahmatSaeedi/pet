r"""LONG program (about an hour): one input of the book times 1.1, and every chapter between it and the studios run again.

  python -X utf8 companion/ch70/rerun.py WORKDIR variant [variant ...]
It copies the data, the programs and the outputs of the project into WORKDIR/variant, edits ONLY that copy, runs the chapters
of the variant in order there, reads the numbers of common.S from the copy and writes them into expected/rerun.json beside
the present values of the book.  It is not part of run_all.py; checks.py stops if the present values have moved since."""
import json
import math
import os
import shutil
import subprocess
import sys

import common as c

F = 1.1
MAIN = "data/homayoun-register.yml"


def reg(ch):
    return f"data/register.d/ch{ch:02d}.yml"


OWNER = [(MAIN, "{value: 250, unit: MBq, tag: c, name_fa: \"فعالیت تجویزی میانگین",
          "{value: 275, unit: MBq, tag: c, name_fa: \"فعالیت تجویزی میانگین")]
# the same number, typed again as an input of another group; the last two are results of it, typed as inputs
COPIES = [(reg(2), "fdg: 250", "fdg: 275"),
          (reg(34), "setup_min: 10.0, activity_MBq: 250.0", "setup_min: 10.0, activity_MBq: 275.0"),
          (reg(34), "syringe_MBq: 250.0", "syringe_MBq: 275.0"),
          (reg(35), "activity_per_syringe_MBq: 250", "activity_per_syringe_MBq: 275"),
          (reg(43), "dose_activity_MBq_at_injection: 250", "dose_activity_MBq_at_injection: 275"),
          (reg(60), "syringe_MBq_at_injection: 250.0", "syringe_MBq_at_injection: 275.0"),
          (reg(61), "dose_MBq_at_arrival: 250.0", "dose_MBq_at_arrival: 275.0"),
          (reg(69), "dose_MBq_at_injection: 250.0", "dose_MBq_at_injection: 275.0")]
RESULTS = [(reg(32), "fdg_batch_GBq_EOB: 31.4", "fdg_batch_GBq_EOB: 34.54"),
           (reg(58), "A_eob_MBq: 45500.0", "A_eob_MBq: 50050.0")]
CODE = [("companion/ch35/workflow.py", "def per_task(a_inj_mbq=250.0", "def per_task(a_inj_mbq=275.0")]   # found because the staff dose did not move
# not a copy of the number: with 275 MBq one plan of the old count (all twenty doses from one batch) needs more than the saturation activity
# found later by a second reader, line by line: results of the 250 typed in two studio programs.  Nobody had written an expectation for them
TYPED = [("companion/ch31/ds4_prod.py", '("campus 1", 9.0, 400.0)', '("campus 1", 9.9, 400.0)'),
         ("companion/ch31/ds4_prod.py", '("campus 2", 7.2, 580.0)', '("campus 2", 7.9, 580.0)'),
         ("companion/ch61/ds10_day.py", "100 * (EOB / 45.5 - 1)", "100 * (EOB / 50.05 - 1)")]
GUARD = [("companion/ch61/ds10.py", "-nb * math.log(1 - eob / SAT) / LF]", "-nb * math.log(1 - eob / SAT) / LF if eob < SAT else math.inf]")]
FLUX = [(reg(10), "1.9017e+14, 2.5852e+14, 3.3896e+14]", "2.09187e+14, 2.84372e+14, 3.72856e+14]"),
        (reg(10), "1.9498e+14, 2.6352e+14, 3.4551e+14]", "2.14478e+14, 2.89872e+14, 3.80061e+14]"),
        # the result of that flux, typed as an input of Chapter 6; and the pneumatic value typed once more in Chapter 26
        (reg(6), "[1.6e+14, 3.1e+13, 6.0e+13, 1.0e+13]", "[1.76e+14, 3.41e+13, 6.6e+13, 1.1e+13]"),
        (reg(26), "phi_th: 1.0e+13, f: 150.0", "phi_th: 1.1e+13, f: 150.0")]
QUAKE = [(reg(42), "{pga: {c0: -1.55,", f"{{pga: {{c0: {-1.55 + math.log(F):.10f},")]
VARIANTS = {
    "activity_owner": (OWNER, [1, 5, 28, 31, 34, 35, 43, 57, 58, 60, 61, 69]),
    "activity_data": (OWNER + COPIES + RESULTS, [1, 5, 28, 29, 31, 32, 34, 35, 40, 41, 43, 44, 57, 58, 59, 60, 61, 69]),
    "activity_all": (OWNER + COPIES + RESULTS + CODE, [1, 5, 28, 29, 31, 32, 34, 35, 40, 41, 43, 44, 57, 58, 59, 60, 61, 69]),
    "activity_fifteen": (OWNER + COPIES + RESULTS + CODE + TYPED, [1, 5, 28, 29, 31, 32, 34, 35, 40, 41, 43, 44, 57, 58, 59, 60, 61, 69]),
    "flux": (FLUX, [6, 3, 4, 5, 7, 8, 9, 10, 11, 13, 14, 15, 17, 25, 26, 18, 23, 24, 27, 31, 32, 35, 50, 68]),
    "ground_motion": (QUAKE, [42, 41, 44, 45, 46, 47]),
}
FOLDERS = ["companion", "data", "chapters", "appendices", "diagrams", "outline", "refs", "research", "tools"]


def prepare(box, edits):
    os.makedirs(box)
    skip = shutil.ignore_patterns("*.pdf", "*.svg", "*.png", "__pycache__")
    for f in FOLDERS:
        shutil.copytree(os.path.join(c.ROOT, f), os.path.join(box, f), ignore=skip)
    shutil.copy(os.path.join(c.ROOT, "_quarto.yml"), box)
    for f, old, new in edits + GUARD:
        p = os.path.join(box, f)
        with open(p, encoding="utf-8") as fh:
            t = fh.read()
        if t.count(old) != 1:
            raise SystemExit(f"{f}: {old!r} found {t.count(old)} times, wanted once")
        with open(p, "w", encoding="utf-8", newline=c.NL) as fh:
            fh.write(t.replace(old, new))


def run(box, ch):
    d = os.path.join(box, "companion", f"ch{ch:02d}")
    env = dict(os.environ, PYTHONUTF8="1", PYTHONPATH=os.path.join(box, "companion"))
    with open(os.path.join(d, "run_all.py"), encoding="utf-8") as fh:
        src = fh.read()
    jobs = [["run_all.py"] + (["--studio"] if "--studio" in src else [])]
    jobs += [[f] for f in sorted(os.listdir(d)) if f.startswith("ds") and f.endswith(".py") and f[:-3] not in src
             and not f.endswith(("_lib.py", "_streets.py", "_causes.py", "_fig.py"))]
    for j in jobs:
        r = subprocess.run([sys.executable, os.path.join(d, j[0])] + j[1:], cwd=box, env=env, capture_output=True)
        print(f"  chapter {ch} {j[0]}: exit {r.returncode}", flush=True)


def touched(box):
    """Report sections whose studio printed something else in the copy (its expected/ds*.txt)."""
    out = []
    for s, ch in c.STUDIO_CH.items():
        d = os.path.join("companion", f"ch{ch:02d}", "expected")
        for f in sorted(os.listdir(os.path.join(c.ROOT, d))):
            if f.startswith("ds") and f.endswith(".txt"):
                x, y = (open(os.path.join(r, d, f), encoding="utf-8").read() for r in (c.ROOT, box))
                if x != y:
                    out.append(s)
                    break
    return out


def collect(box):
    return c.all_values(box)


def store(name, box):
    p = os.path.join(c.HERE, "expected", "rerun.json")
    cur = {}
    if os.path.exists(p):
        with open(p, encoding="utf-8") as fh:
            cur = json.load(fh)
    edits, chapters = VARIANTS[name]
    cur["before"] = c.all_values()
    cur[name] = {"factor": F, "places": len(edits), "chapters": chapters, "touched": touched(box), "after": collect(box)}
    with open(p, "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(c.NL)


if __name__ == "__main__":
    work, names = os.path.abspath(sys.argv[1]), sys.argv[2:]
    for nm in names:
        b = os.path.join(work, nm)
        if not os.path.exists(b):
            prepare(b, VARIANTS[nm][0])
            for k in VARIANTS[nm][1]:
                run(b, k)
        store(nm, b)
        print(nm, "stored")
