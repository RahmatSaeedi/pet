"""Lessons h-dispense, h-transport, h-waste: fingers, a walking patient, the
waste store. Output: expected/l_hot.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


def w_transm(t_mm):
    return math.exp(-m.mu_lin("W") * t_mm / 10.0)


def corridor_pass(a_mbq, d_m, v_m_s, body):
    """Dose to a still person from one patient walking past (long straight line)."""
    return m.pass_dose_uSv(c.GAMMA, a_mbq, v_m_s, d_m, body)


def waste_year():
    """(register row, Gamma F-18, F-18 MBq h per day, Gamma Cu-64, Cu-64 MBq h per week).
    Gamma of Cu-64 is Chapter 32's, all lines above 30 keV, 1346 keV included."""
    ws = c.r("waste_store")
    return (ws, c.GAMMA, ws["f18_deposit_GBq_per_day"] * 1e3 * m.tau_h("F-18"), c.key(32, "gammaK.Cu-64"),
            ws["cu64_deposit_GBq_per_week"] * 1e3 * m.tau_h("Cu-64"))


def waste_dose(d_m=None):
    """(F-18, Cu-64) mSv a year at distance d, no wall."""
    ws, g, f, gc, cu = waste_year()
    d = ws["d_m"] if d_m is None else d_m
    return g * f * c.UP["days_per_year"] / d ** 2 / 1000.0, gc * cu * 50 / d ** 2 / 1000.0


def main():
    rep = Report()
    dsp, tr, g = c.r("dispensing"), c.r("transport"), c.GAMMA
    r = dsp["finger_distance_cm"] / 100.0
    n_year = dsp["doses_per_day"] * dsp["days_per_year"]
    rep.line("Finger at 2 cm from one 250 MBq syringe, 30 s")
    rep.kv("kerma rate, no shield (mGy/h)", g * dsp["syringe_MBq"] / r ** 2 / 1000, ".1f")
    rep.line("W mm  transmission   uGy per syringe   mGy a year")
    for t in dsp["shield_w_mm"]:
        d = m.hand_dose_uSv(g, dsp["syringe_MBq"], r, dsp["handling_s"], w_transm(t))
        rep.line(f"{t:4.1f} {w_transm(t):10.3f} {d:16.0f} {d * n_year / 1000:14.0f}")
    rep.line()
    v, d1m = tr["speed_m_s"], tr["d_corridor_m"]
    a_up = c.A_FDG * m.decay_factor(c.UP["uptake_min"])
    a_bk = c.A_FDG * m.decay_factor(c.UP["uptake_min"] + c.UP["setup_min"] + c.UP["scan_min"])
    p1, p2 = corridor_pass(a_up, d1m, v, c.FB), corridor_pass(a_bk, d1m, v, c.FB)
    rep.line("Walking patient")
    rep.kv("activity on the way there / back (MBq)", f"{a_up:.1f} / {a_bk:.1f}")
    rep.kv("rate at 1 m from the standing patient (uSv/h)", g * c.FB * a_up, ".2f")
    rep.kv("equal standing time pi d / v (s)", math.pi * d1m / v, ".2f")
    rep.kv("one pass, there / back (uSv)", f"{p1:.4f} / {p2:.4f}")
    for half in (1.0, 5.0):
        rep.kv(f"share of the stretch +-{half:.0f} m", 2 / math.pi * math.atan(half / d1m), ".3f")
    n_pat = c.UP["scanners_now"] * c.UP["patients_per_scanner_day"] * c.UP["days_per_year"]
    rep.kv("patients a year", n_pat, ".0f")
    rep.kv("a year of passes, person always there (uSv)", n_pat * (p1 + p2), ".0f")
    el = m.hand_dose_uSv(g, a_up * c.FB, tr["d_elevator_m"], tr["elevator_s"])
    rep.kv("lift, 0.8 m, 30 s (uSv)", el, ".3f")
    rep.kv("lift / pass", el / p1, ".1f")
    rep.line()
    ws, g, f, gc, cu = waste_year()
    fy, cy = waste_dose()
    rep.line("Waste store at 1.5 m, no wall")
    rep.kv("mean life F-18 / Cu-64 (h)", f"{m.tau_h('F-18'):.3f} / {m.tau_h('Cu-64'):.2f}")
    rep.kv("one day of F-18, A0 tau (MBq h)", f, ".0f")
    rep.kv("one week of Cu-64, A0 tau (MBq h)", cu, ".0f")
    rep.kv("Gamma Cu-64 (uGy m2/(MBq h))", gc, ".5f")
    rep.kv("F-18 a year (mSv)", fy, ".2f")
    rep.kv("Cu-64 a year (mSv)", cy, ".2f")
    rep.kv("sum (mSv)", fy + cy, ".2f")
    rep.kv("share of the dose of one F-18 deposit in the first 6 h", 1 - math.exp(-6 / m.tau_h("F-18")), ".3f")
    rep.kv("share of the dose of one Cu-64 deposit in the first 24 h", 1 - math.exp(-24 / m.tau_h("Cu-64")), ".3f")
    rep.save("companion/ch34/expected/l_hot.txt")


if __name__ == "__main__":
    main()
