"""Worked example 31-7 (N): manganese in an iron matrix, bare against
cadmium-covered irradiation, with the threshold reaction Fe-56(n,p)Mn-56.
Position: the pneumatic tube. Both routes use the same teaching ratio r of fast to thermal flux and the
same cross section sigma_f, so what differs is only whether the thermal
signal is kept (bare) or removed (covered). Output: expected/we7_interf.txt
"""
from __future__ import annotations

import common as c
from common import Report, data, m
import l_h_extra as h


# [start: bias]
def bias_percent(w_true, apparent, e_share=1.0):
    """Interference as a percentage of the true mass (base: true mass).
    A cover multiplies the interference by 1/E."""
    return 100.0 * apparent / e_share / w_true
# [end: bias]


def main():
    ex = c.reg("examples")["we7"]
    tr = data.nuclear()["threshold_reactions"]["Fe-56(n,p)Mn-56"]
    f = c.position(ex["position"])["f"]
    s0, i0 = c.xs("Mn-55", "sigma_g"), c.xs("Mn-55", "I_g")
    q0 = m.q0_of(s0, i0)
    e = h.epi_share(q0, f)
    rf = ex["fast_over_thermal"]
    app = h.apparent_mass_ug_per_g(tr["abundance_pct"], c.aw("Fe"),
                                   tr["sigma_mb"], rf, c.aw("Mn"),
                                   s0, q0, f)
    rep = Report()
    rep.line("WE 31-7: Mn in iron, bare against Cd-covered, r = %g" % rf)
    rep.kv("Q0 of Mn-55", q0, ".4f")
    rep.kv("f of the position", f, ".1f")
    rep.kv("E = Q0/(f+Q0)", e, ".5f")
    rep.kv("1/E", 1 / e, ".3f")
    rep.kv("apparent Mn, ug per g Fe (bare)", app, ".3f")
    rep.kv("apparent Mn, ug per g Fe (covered)", app / e, ".2f")
    rep.line()
    rows = []
    for w in (ex["true_mn_ug_per_g"], 1000.0):
        rows.append([w, bias_percent(w, app), bias_percent(w, app, e)])
    rep.table(["true Mn ug/g", "bare bias %", "covered bias %"], rows,
              [".0f", ".2f", ".1f"])
    rep.line("base: the true Mn mass of the element Mn, not of a compound")
    rep.line("mass at 10 percent bias (ug/g): bare %.1f, covered %.0f"
             % (app / 0.10, app / e / 0.10))
    rep.save("companion/ch31/expected/we7_interf.txt")


if __name__ == "__main__":
    main()
