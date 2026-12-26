"""WE 2-2 (N): count rates and NECR of the teaching scanner HS-1 versus the
activity concentration of a NEMA-like phantom; the NECR peak; the clinical
operating point of an FDG patient (eq-ch02-rates, eq-ch02-necr, eq-ch02-peak).
solve() is the lesson's teaching scanner; second_hand() is the example: an
older scanner with slower electronics (teach02.old_scanner, A-039).
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

import inputs
import model
from inputs import data, T_HALF_F18 as TH
from homayoun.report import Report, write_csv

TABLE = [1, 2, 5, 10, 20, 30, 40, 60]                 # kBq/mL


# [start: solve]
def solve():
    sc = inputs.scanner_hs1()
    a = np.linspace(0.05, 80.0, 16000)                # numerical check grid
    t, s, r, _, _ = model.count_rates(a, sc)
    peaks = {}
    for k in (1.0, 2.0):
        a_pk = model.necr_peak(sc, k)                  # closed form
        n = model.necr(t, s, r, k)
        i = int(np.argmax(n))                          # grid maximum
        tp, sp, rp, _, _ = model.count_rates(a_pk, sc)
        peaks[k] = (a_pk, a[i], float(model.necr(tp, sp, rp, k)), tp, rp)
    a_op = model.operating_concentration(
        data.reg("fdg.admin_activity_MBq"), data.reg("fdg.uptake_min"), TH,
        data.reg("pet_protocol.body_volume_L"))
    t0, s0, r0, _, _ = model.count_rates(a_op, sc)
    op = (a_op, float(model.necr(t0, s0, r0, 1.0)), t0, s0, r0)
    return sc, peaks, op
# [end: solve]


def second_hand():
    """The used scanner: model, table rows, peak and the FDG patient."""
    o = data.reg("teach02.old_scanner")
    sc = replace(inputs.scanner_hs1(), trues=1e3 * o["trues_kcps_per_kBqmL"],
                 window_s=1e-9 * o["ctw_ns"], dead_s=1e-9 * o["deadtime_ns"])
    rows = []
    for a in (2, 5, 10, 20, 30, 40):
        t, s, r, _, _ = model.count_rates(a, sc)
        rows.append([a, t / 1e3, s / 1e3, r / 1e3, model.necr(t, s, r) / 1e3])
    grid = np.linspace(0.05, 80.0, 16000)
    t, s, r, _, _ = model.count_rates(grid, sc)
    a_grid = float(grid[int(np.argmax(model.necr(t, s, r)))])
    pk = model.necr_peak(sc, 1.0)
    return sc, rows, pk, a_grid, {a: float(model.necr(*model.count_rates(a, sc)[:3]))
                                  for a in (pk, solve()[2][0])}


def main():
    sc, peaks, op = solve()
    r = Report()
    r.line("HS-1 teaching scanner (Appendix D, group hs1)")
    r.kv("trues per kBq/mL, no dead time", sc.trues / 1e3, ".0f", "kcps")
    r.kv("scatter fraction", sc.sf, ".2f")
    r.kv("window 2 tau / dead time tau_d", f"{sc.window_s * 1e9:.1f} / "
         f"{sc.dead_s * 1e9:.0f}", unit="ns")
    r.line()
    rows = []
    for a in TABLE:
        t, s, rr, _, _ = model.count_rates(a, sc)
        p = t + s + rr
        rows.append([a, p / 1e3, t / 1e3, s / 1e3, rr / 1e3,
                     model.necr(t, s, rr, 1.0) / 1e3, model.necr(t, s, rr, 2.0) / 1e3,
                     rr / t])
    r.table(["a kBq/mL", "P", "T", "S", "R", "NECR1", "NECR2", "R/T"], rows,
            ["g", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f", ".2f"])
    r.line("rates in kcps; NECR1 with k = 1, NECR2 with k = 2")
    r.line()
    for k, (a_pk, a_grid, n_pk, tp, rp) in peaks.items():
        r.kv(f"peak (k = {k:.0f}): closed form / grid",
             f"{a_pk:.2f} / {a_grid:.2f}", unit="kBq/mL")
        r.kv(f"  peak NECR (k = {k:.0f})", n_pk / 1e3, ".0f", "kcps")
        r.kv(f"  R/T at the peak (k = {k:.0f})", rp / tp, ".2f")
    r.line()
    a_op, n_op, t0, s0, r0 = op
    r.line("FDG patient: 250 MBq, 60 min uptake, 75 L (operating point)")
    r.kv("mean concentration at scan start", a_op, ".2f", "kBq/mL")
    r.kv("NECR (k = 1) at operating point", n_op / 1e3, ".1f", "kcps")
    r.kv("NECR / peak NECR (k = 1)", n_op / peaks[1.0][2], ".3f")
    r.kv("peak concentration / operating", peaks[1.0][0] / a_op, ".1f")
    r.kv("R/T at operating point", r0 / t0, ".3f")
    r.kv("NECR / T at operating point", n_op / t0, ".3f")
    r.kv("low-rate limit of NECR / T = 1 - SF", 1 - sc.sf, ".3f")
    r.line()
    old, rows, pk, a_grid, val = second_hand()
    q = old.sf / (1 - old.sf)
    r.line("Second-hand scanner (WE 2-2)")
    r.kv("trues per kBq/mL; window; dead time",
         f"{old.trues / 1e3:.0f} kcps; {old.window_s * 1e9:.1f} ns; "
         f"{old.dead_s * 1e9:.0f} ns")
    r.kv("kappa = 2 tau_d S", 2 * old.dead_s * old.singles, ".4f", "mL/kBq")
    c_r = 0.5 * old.window_s * old.pair_frac * old.singles ** 2
    r.kv("c_R; c_0 = c_T (1 + q)", f"{c_r:.1f}; {old.trues * (1 + q):.0f}")
    r.table(["a kBq/mL", "T", "S", "R", "NECR1"], rows, ["g"] + [".0f"] * 4)
    r.kv("peak: closed form / grid", f"{pk:.2f} / {a_grid:.2f}", unit="kBq/mL")
    n_pk, n_op = val[pk], val[a_op]
    r.kv("peak NECR", n_pk / 1e3, ".0f", "kcps")
    r.kv("  over the teaching scanner's peak", n_pk / peaks[1.0][2], ".2f")
    r.kv("NECR for our FDG patient", n_op / 1e3, ".1f", "kcps")
    r.kv("  over the teaching scanner's value", n_op / op[1], ".2f")
    r.kv("minutes for the counts of our 20 min", 20 * op[1] / n_op, ".1f", "min")
    r.save("companion/ch02/expected/we2_necr.txt")

    a = np.linspace(0.0, 70.0, 141)[1:]
    t, s, rr, _, _ = model.count_rates(a, sc)
    write_csv("diagrams/data/ch02-necr.csv",
              ["a", "P", "T", "S", "R", "N1", "N2"],
              [[x, (p1 + p2 + p3) / 1e3, p1 / 1e3, p2 / 1e3, p3 / 1e3,
                model.necr(p1, p2, p3, 1.0) / 1e3, model.necr(p1, p2, p3, 2.0) / 1e3]
               for x, p1, p2, p3 in zip(a, t, s, rr)])
    write_csv("diagrams/data/ch02-necr-marks.csv", ["a1", "n1", "a2", "n2", "aop"],
              [[peaks[1.0][0], peaks[1.0][2] / 1e3, peaks[2.0][0],
                peaks[2.0][2] / 1e3, op[0]]])


if __name__ == "__main__":
    main()
