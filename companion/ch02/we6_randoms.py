"""WE 2-6 (A): random coincidences -- one detector pair, the whole HS-1
scanner, the coincidence window and the way randoms are estimated
(eq-ch02-randoms, eq-ch02-randoms-scanner, eq-ch02-necr).
"""
from __future__ import annotations

from dataclasses import replace

import inputs
import model
from inputs import data, C_LIGHT, T_HALF_F18 as TH
from homayoun.report import Report


# [start: solve]
def solve():
    s1 = s2 = 1e3 * data.reg("hs1.pair_singles_kcps")
    wins = [("Discovery MI", data.reg("pet_scanners.dmi_ctw_ns")),
            ("Vision / HS-1", data.reg("pet_scanners.vision_ctw_ns")),
            ("narrow (teaching)", data.reg("hs1.narrow_ctw_ns"))]
    # pairs and the farthest accepted annihilation from the LOR middle:
    # |dt| = 2x/c <= tau, so x <= c tau / 2 (tau = half the window)
    pair = [(n, w, model.randoms_pair(1e-9 * w, s1, s2),
             C_LIGHT * 0.5e-9 * w / 2 * 100) for n, w in wins]
    d_ring = data.reg("pet_scanners.vision_ring_cm") / 100.0      # m
    t_cross = d_ring / C_LIGHT * 1e9   # ns: tau to accept up to the ring
    fov = 0.70                                # m, transaxial FOV (teaching)
    w_fov = 2 * fov / C_LIGHT * 1e9           # ns: full window, whole FOV
    sc = inputs.scanner_hs1()
    a_op = model.operating_concentration(
        data.reg("fdg.admin_activity_MBq"), data.reg("fdg.uptake_min"), TH,
        data.reg("pet_protocol.body_volume_L"))
    a_pk = model.necr_peak(sc, 1.0)
    scan = []
    for n, w in wins:
        s_w = replace(sc, window_s=1e-9 * w)
        for a in (a_op, 2 * a_op, a_pk):
            t, s, r, _, _ = model.count_rates(a, s_w)
            scan.append((n, a, r / t, float(model.necr(t, s, r, 1.0)),
                         float(model.necr(t, s, r, 2.0))))
    return s1, pair, t_cross, w_fov, scan
# [end: solve]


def main():
    s1, pair, t_cross, w_fov, scan = solve()
    r = Report()
    r.kv("singles of each detector S1 = S2", s1 / 1e3, ".0f", "kcps")
    r.table(["window", "2tau ns", "R cps", "x max cm"],
            [list(x) for x in pair], ["s", ".1f", ".1f", ".1f"])
    r.line("x max = c tau / 2: farthest accepted point from the LOR middle")
    r.kv("tau to accept up to the ring, D/c", t_cross, ".2f", "ns")
    r.kv("2 tau for a 70 cm transaxial FOV", w_fov, ".2f", "ns")
    r.line()
    r.line("Whole HS-1 scanner: operating point, twice it, NECR peak (k=1)")
    r.table(["window", "a kBq/mL", "R/T", "NECR1 kcps", "NECR2 kcps"],
            [[n, a, rt, n1 / 1e3, n2 / 1e3] for n, a, rt, n1, n2 in scan],
            ["s", ".2f", ".3f", ".1f", ".1f"])
    r.save("companion/ch02/expected/we6_randoms.txt")


if __name__ == "__main__":
    main()
