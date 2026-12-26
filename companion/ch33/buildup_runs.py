"""Buildup of an isotropic point source in an infinite medium: the book's own
Monte Carlo for every case the chapter uses.  HEAVY (minutes): the CSV files
in diagrams/data/ch33-buildup-*.csv are a cache that the lesson programs read;
run `python buildup_runs.py --refresh` to recompute them.  Without --refresh
the existing CSVs are kept and only reported.

Two runs per case: analog tracking out to 10 mfp (1e6 histories) and geometry
splitting (cells 2 mfp wide, 5 copies per cell) out to 16 mfp (2e5 histories);
shells wider than 10 mfp are taken from the second run.
"""
import csv
import multiprocessing as mp
import os
import sys

import numpy as np

import common as C
from common import m

CASES = [("water", 0.5), ("water", 1.0), ("water", 2.0),
         ("concrete", 0.5), ("concrete", 1.0), ("concrete", 2.0),
         ("iron", 1.0), ("lead", 0.5), ("lead", 1.0), ("lead", 2.0)]


def run_case(args):
    medium, E0 = args
    s = C.reg("mc_settings")
    med = m.make_medium(medium)
    ea = np.arange(0.0, s["analog_max_mfp"] + 1e-9, s["shell_mfp"])
    es = np.arange(s["analog_max_mfp"], s["max_mfp"] + 1e-9, s["shell_mfp"])
    ra = m.point_buildup(med, E0, ea, n_hist=s["n_hist"], n_batch=10, seed=s["seed"])
    rs = m.point_buildup(med, E0, es, n_hist=s["n_hist_split"], n_batch=10, seed=s["seed"] + 1,
                         split_mfp=s["split_mfp"], split_factor=s["split_factor"])
    rows = [(x, b, e, "analog") for x, b, e in zip(ra["mfp"], ra["B"], ra["se"])]
    rows += [(x, b, e, "split") for x, b, e in zip(rs["mfp"], rs["B"], rs["se"])]
    os.makedirs(C.DATA_DIR, exist_ok=True)
    with open(C.csv_path(medium, E0), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["mfp", "B", "se", "source"])
        for x, b, e, src in rows:
            w.writerow([f"{x:.5f}", f"{b:.6g}", f"{e:.4g}", src])
    return medium, E0


def main():
    refresh = "--refresh" in sys.argv
    todo = [c for c in CASES if refresh or not os.path.exists(C.csv_path(*c))]
    if todo:
        with mp.Pool(min(6, len(todo))) as pool:
            for medium, E0 in pool.imap_unordered(run_case, todo):
                print("done", medium, E0, flush=True)
    rep = C.Report()
    rep.line("Buildup runs (cached CSV in diagrams/data/ch33-buildup-*.csv)")
    xs = [1, 2, 4, 7, 10, 15]
    rep.table(["case"] + [f"{x} mfp" for x in xs],
              [[f"{me} {E:g} MeV"] + list(C.b_at(C.load_case(me, E), xs)) for me, E in CASES],
              ["s"] + ["8.3g"] * len(xs))
    rep.save("companion/ch33/expected/buildup_runs.txt")
    print(rep.text())


if __name__ == "__main__":
    main()
