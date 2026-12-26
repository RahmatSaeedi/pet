"""Lesson c-network: piecewise irradiation with the matrix exponential; a stop
inside a 14 d Lu-177 irradiation, with and without burn-out, checked against
Chapter 14's closed forms. Output: expected/l_c_cycles.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
from homayoun.chapters import load


# [start: solve]
def eob_activity(net, n0, segments):
    """Lu-177 activity (Bq) at the end of a list of (duration, on) segments."""
    n = net.history(n0, segments)
    return n[1] * net.lam[1]


def build(burn_on: bool, target_on: bool):
    """Two-node network [Lu-176, Lu-177]; switches turn burn-out and target
    depletion off so the Chapter 14 limit can be reproduced."""
    sc = c.lu_direct()
    p = sc["r176"] * (1 - sc["bm"])
    b = sc["r176"] if target_on else 0.0
    burn = sc["burn"] if burn_on else 0.0
    net = m.Network(["T", "P"], [0.0, sc["lam177"]], [b, burn],
                    {(0, 1): p}, {})
    return net, sc


def stop_loss(net, ts, toff, T, resume):
    full = eob_activity(net, [1.0, 0.0], [(T, True)])
    segs = ([(ts, True), (toff, False), (T - ts, True)] if resume
            else [(ts, True), (toff, False), (T - ts - toff, True)])
    return 1.0 - eob_activity(net, [1.0, 0.0], segs) / full
# [end: solve]


def main():
    r = Report()
    m14 = load(14, "model")
    sc = c.lu_direct()
    lam = sc["lam177"]
    T, toff = 14.0 * c.DAY, 1.0 * c.DAY
    r.line("A stop of 1 d inside a 14 d Lu-177 irradiation (loss of EOB activity,")
    r.line("percentage of the uninterrupted EOB activity of the same model)")
    rows = []
    for ts_d in (1, 7, 13):
        ts = ts_d * c.DAY
        row = [ts_d]
        for burn_on, tgt_on in ((False, False), (True, True)):
            net, _ = build(burn_on, tgt_on)
            row.append(100 * stop_loss(net, ts, toff, T, False))
            row.append(100 * stop_loss(net, ts, toff, T, True))
        # Chapter 14 closed forms, as a fraction of its saturation value
        full = 1.0 - math.exp(-lam * T)
        row.append(100 * m14.loss_planned_day(lam, T, ts, toff) / full)
        row.append(100 * m14.loss_delayed_end(lam, T, ts, toff) / full)
        rows.append(row)
    r.table(["ts d", "plain fix", "plain ext", "burn fix", "burn ext",
             "Ch14 fix", "Ch14 ext"], rows,
            [".0f", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line("plain = constant target, no burn-out (the Ch 14 model);")
    r.line("burn = target depletion and Lu-177 burn-out; fix = target out at")
    r.line("the planned time; ext = irradiation resumed and end delayed")
    r.line()
    net, _ = build(True, True)
    full = eob_activity(net, [1.0, 0.0], [(T, True)])
    net0, _ = build(False, False)
    full0 = eob_activity(net0, [1.0, 0.0], [(T, True)])
    r.kv("EOB activity per atom, 14 d, burn-out", full / lam, ".5f")
    r.kv("EOB activity per atom, 14 d, plain", full0 / lam, ".5f")
    r.kv("ratio burn-out / plain", full / full0, ".4f")
    r.save("companion/ch25/expected/l_c_cycles.txt")


if __name__ == "__main__":
    main()
