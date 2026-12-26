"""Two reruns with one assumption changed.
1. Wall thickness of lesson c3 with the slab Monte Carlo transmission of
   Chapter 34 in place of the infinite-medium buildup of Chapter 33.
2. The campus table without any trip of the reactor (its slot stays empty).
Output: expected/l_extra.txt"""
import csv
import math
import os

import numpy as np

import common as c
from common import Report, ROOT, m
from l_c4_campus import thickness_for
from l_e3_search import LAY_A, LAY_B, zoned_mask


def slab():
    xs, bs = [], []
    with open(os.path.join(ROOT, "diagrams", "data", "ch34-transmission.csv"), encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["mat"] == "2":
                xs.append(float(row["x_cm"]))
                bs.append(math.log(float(row["B"])))
    return np.array(xs), np.array(bs)


def slab_thickness(b):
    """Depth (cm) at which the slab transmission falls to b (log-linear)."""
    xs, lb = slab()
    if b >= 1.0:
        return 0.0
    return float(np.interp(-math.log(b), -lb, xs))


def costs(perms, drop=None):
    w = m.weights()
    tot = np.zeros(len(perms))
    ir = m.nodes().index("R")
    rr, cc = perms // 3, perms % 3
    for f, i, j, n in m.flow_pairs():
        if drop and ir in (i, j):
            continue
        a = (rr[:, i], cc[:, i]) if i < 9 else m.GATE_XY[i - 9]
        b = (rr[:, j], cc[:, j]) if j < 9 else m.GATE_XY[j - 9]
        tot += w[f] * n * (np.abs(a[0] - b[0]) + np.abs(a[1] - b[1]))
    return tot


def main():
    r = Report()
    d = m.reg("rad_designation")
    rf = m.reg("wall_options")["source_to_wall_face_m"]
    lims = (d["controlled_mSv_per_a"], d["supervised_mSv_per_a"], d["public_constraint_mSv_per_a"])
    rows = []
    for nm, d1 in (("uptake room", m.published(34, "uptake_room.D1_annual_at_1m")),
                   ("scan room", m.published(34, "scan_room.D1_annual_at_1m")),
                   ("waste store", m.published(34, "waste_store.annual_no_wall") * 1.5 ** 2)):
        for lim in lims:
            t1 = thickness_for(d1, rf, lim)
            rows.append([nm, lim, lim * rf ** 2 / d1, ">=45" if t1 > 44.9 else f"{t1:.1f}", slab_thickness(lim * rf ** 2 / d1)])
    r.line("concrete at the wall face, 1.5 m: point buildup against slab Monte Carlo")
    r.table(["source", "mSv/a", "B needed", "buildup cm", "slab MC cm"], rows, ["", ".1f", ".4f", "", ".1f"])
    r.line()
    from itertools import permutations
    perms = np.array(list(permutations(range(9))), dtype=np.int8)
    full, no = costs(perms), costs(perms, True)
    ix = {tuple(p): k for k, p in enumerate(perms.tolist())}
    fmt = lambda p: "/".join("".join(x) for x in m.grid_from_perm(tuple(p)))
    rows = []
    for nm, lay in (("A", LAY_A), ("B", LAY_B), ("C", [list(x) for x in ("MAT", "RPF", "WLC")]),
                    ("D", [list(x) for x in ("CAT", "RPF", "WML")])):
        k = ix[tuple(m.perm_from_grid(lay))]
        rows.append([nm, fmt(perms[k]), full[k], no[k], full[k] / full.min() - 1, no[k] / no.min() - 1])
    r.line("campus tables with and without the trips of the reactor")
    r.table(["table", "layout", "J", "J no R", "above min", "above min no R"], rows, ["", "", ".1f", ".1f", ".3f", ".3f"])
    k = int(np.argmin(no))
    r.kv("lowest J without R", f"{fmt(perms[k])}  {no[k]:.1f}")
    mask = zoned_mask(perms)
    kz = int(np.argmin(np.where(mask, no, np.inf)))
    r.kv("lowest zoned J without R", f"{fmt(perms[kz])}  {no[kz]:.1f}")
    r.save(c.OUT + "l_extra.txt")


if __name__ == "__main__":
    main()
