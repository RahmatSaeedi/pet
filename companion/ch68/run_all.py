"""Run every Chapter 68 program in order (outputs, checks, hand-over, figure data, tables, exercises) and then
SAY WHICH GENERATED FILES CHANGED.

Each program rewrites its own `expected/` file, so nothing can be compared after the fact.  This script therefore
reads every generated file BEFORE the run, keeps the bytes, and reports `same` / `CHANGED` / `new` per file
afterwards, with a count.  The direction of truth is never inverted: the files are what the programs printed, and
an `expected/` file is never edited by hand to agree with the text (D-945).  A CHANGED file after an edit to a
program is expected; a CHANGED file after no edit at all is a defect to chase.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ORDER = ["l_clock", "l_cycle", "l_inventory", "l_steel", "l_light", "l_concrete", "l_waste", "l_fuel", "l_cut", "l_cost", "l_fund",
         "l_design", "l_records", "l_survey", "l_twowalls", "l_firm", "l_report", "we", "checks", "handover", "figdata", "gen_tables", "exercises"]

# everything the programs above write, by the place it is written to
WATCH_DIRS = [os.path.join(HERE, "expected"), os.path.join(ROOT, "diagrams", "data")]
WATCH_GLOBS = [(os.path.join(ROOT, "chapters", "68"), "_68-gen-"), (os.path.join(ROOT, "chapters", "68"), "_68-x-"),
               (os.path.join(ROOT, "appendices", "G"), "_G-ch68")]


def watched():
    out = []
    for d in WATCH_DIRS:
        if os.path.isdir(d):
            out += [os.path.join(d, f) for f in sorted(os.listdir(d)) if "ch68" in f or d.endswith("expected")]
    for d, pre in WATCH_GLOBS:
        if os.path.isdir(d):
            out += [os.path.join(d, f) for f in sorted(os.listdir(d)) if f.startswith(pre)]
    return [p for p in out if os.path.isfile(p)]


def snapshot():
    return {p: open(p, "rb").read() for p in watched()}


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    before = snapshot()
    print(f"--- snapshot of {len(before)} generated files taken", flush=True)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            print(f"--- {name} (missing, skipped)", flush=True)
            continue
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
    after = snapshot()
    same = changed = new = 0
    for p in sorted(set(before) | set(after)):
        rel = os.path.relpath(p, ROOT).replace(os.sep, "/")
        if p not in before:
            print(f"new      {rel}")
            new += 1
        elif p not in after:
            print(f"REMOVED  {rel}")
            changed += 1
        elif before[p] == after[p]:
            same += 1
        else:
            print(f"CHANGED  {rel}")
            changed += 1
    print(f"--- compared {len(after)} generated files: {same} same, {changed} changed, {new} new")
