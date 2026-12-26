"""WE 34-6 (D): waste-store barrier (F-18 daily deposit, Cu-64 weekly).
Output: expected/we6_waste.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
import l_hot as lh


E_HARD = 1.34577                                             # MeV, the weak line of Cu-64 (Chapter 32's data)


def hard_line():
    """(share of the 1346 keV line in the air-kerma constant of Cu-64,
    transmission of that line, its se) behind the lead of the T = 1 wall."""
    from homayoun.chapters import load
    import os
    import yaml
    with open(os.path.join(c.ROOT, "data", "nuclear.d", "ch32.yml"), encoding="utf-8") as fh:
        txt = yaml.safe_load(fh)
    lines = _find(txt, "Cu-64")["lines"]
    m33, ml = load(33, "model"), load(33, "model_layers")
    k = [i * e / 1000 * float(m33.mu_en_rho("air", e / 1000)) for e, i in lines]
    x = c.mc_x(c.P_B / sum(lh.waste_dose()), "Pb")
    r = ml.plane_wall([(m33.make_medium("lead"), x)], E_HARD, n_hist=400000, seed=64)
    return k[1] / sum(k), r["uncollided"] + r["response"], float(r["se_response"]), x


def _find(d, key):
    if isinstance(d, dict):
        if key in d:
            return d[key]
        for v in d.values():
            f = _find(v, key)
            if f is not None:
                return f
    return None


def main():
    ws, g, f18_int, cu_gamma, cu_int = lh.waste_year()
    rep = Report()
    rep.line("WE 34-6: waste store at 1.5 m, F-18 daily + Cu-64 weekly")
    # [start: hand]
    f18_year = g * f18_int * c.UP["days_per_year"] / ws["d_m"] ** 2 / 1000.0
    cu_year = cu_gamma * cu_int * 50 / ws["d_m"] ** 2 / 1000.0
    d_year = f18_year + cu_year                       # mSv a year, no wall
    # [end: hand]
    rep.kv("tau F-18 / Cu-64 (h)", f"{m.tau_h('F-18'):.4f} / {m.tau_h('Cu-64'):.3f}")
    rep.kv("F-18 a year, no wall (mSv)", f18_year, ".2f")
    rep.kv("Cu-64 a year, no wall (mSv)", cu_year, ".2f")
    rep.kv("sum (mSv)", d_year, ".2f")
    rep.line()
    rep.line("wall for the zone-b goal; lead and concrete by three routes")
    rep.line("  T        B      lead mm: narrow     MC  TG-108  (concrete cm below)")
    for t in (1.0, 0.2, 0.05):
        b = c.P_B * 1.0 / (t * d_year)
        b = min(b, 1.0)
        if b >= 1.0:
            rep.line(f"{t:4.2f}   B >= 1")
            continue
        rep.line(f"{t:4.2f} {b:9.5f}  {m.narrow_x(b, 'Pb') * 10:12.2f} {c.mc_x(b, 'Pb') * 10:6.2f} "
                 f"{c.archer_x(b, 'Pb') * 10:8.2f}")
        rep.line(f"       concrete: {m.narrow_x(b, 'concrete'):8.1f} {c.mc_x(b, 'concrete'):6.1f} "
                 f"{c.archer_x(b, 'concrete'):7.1f}")
    rep.line()
    rep.line("share of the dose of one deposit delivered by time t")
    for th in (1.0, 3.0, 6.0, 12.0, 24.0):
        lam = math.log(2) / data.half_life("F-18", "h")
        rep.line(f"t = {th:5.1f} h: F-18 {1 - math.exp(-lam * th):.5f}   "
                 f"Cu-64 {1 - math.exp(-math.log(2) / data.half_life('Cu-64', 'h') * th):.5f}")
    rep.line()
    sh, b1, se, x = hard_line()
    b0, hard = c.P_B / d_year, cu_year * sh
    soft = d_year - hard
    tot = soft * b0 + hard * b1
    rep.line(f"the 1346 keV line of Cu-64 behind the {x * 10:.1f} mm of lead of T = 1")
    rep.kv("share of the line in the constant of Cu-64", sh, ".4f")
    rep.kv("the line, no wall (mSv/a)", hard, ".3f")
    rep.kv("transmission of the line (n = 400000)", f"{b1:.4f} +- {se:.4f}")
    rep.kv("transmission of 511 keV", b0, ".5f")
    rep.kv("dose behind the wall / goal", tot / c.P_B, ".2f")
    rep.kv("share of Cu-64 without / behind the wall", f"{cu_year / d_year:.3f} / {((cu_year - hard) * b0 + hard * b1) / tot:.3f}")
    rep.line()
    rep.line("what is NOT in the wall above: the 1346 keV line of Cu-64, Cu-64")
    rep.line("beta- bremsstrahlung, long-lived contaminants (U-335)")
    rep.save("companion/ch34/expected/we6_waste.txt")


if __name__ == "__main__":
    main()
