"""What kind of feedback gives ANL's peak AND its energy?

For any feedback proportional to the released energy, the Nordheim-Fuchs
model gives s0 E_m / P_max = 2, whatever the size of the feedback is. This
program prints the number for the model, for ANL and for the SPERT tests, and
then makes a test: a small extra negative feedback that starts only above a
chosen mean fuel temperature. The start (110 C) and the slope (0.04 $/K) are
two ASSUMED values. The test shows that a small late feedback is enough to
reach both ANL numbers. It does not show that this is the cause, and it does
not measure the void in ANL's calculation.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

import void as void_table
import we4_spert
import we6_fast
from common import data, dollar, feedback, kin, model, thermal
from homayoun.report import Report


# [start: late]
def with_late_feedback(T_start, slope, rd=1.5, t_end=0.75):
    """1.50 $ in 0.5 s from 1 W; extra feedback -slope (T_f - T_start), $."""
    k, th, fb, D = kin(), thermal(), feedback(), dollar()
    f0 = model.rhs_function(k, th, fb, 1.0, model.ramp(rd * D / 0.5, rho_max=rd * D))

    def f(t, y):
        d = np.array(f0(t, y))
        d[0] -= slope * D * max(0.0, y[7] - T_start) / k.Lam * y[0]
        return d
    s = solve_ivp(f, (0, t_end), model.initial_state(k, th, 1.0), method="Radau",
                  rtol=1e-8, atol=1e-10, max_step=1e-3)
    i = int(np.argmax(s.y[0]))
    return dict(P=s.y[0][i] / 1e6, E=s.y[9][i] / 1e6, Tf=s.y[7][i],
                extra=slope * max(0.0, s.y[7][i] - T_start), t=s.t[i])
# [end: late]


def main():
    rep = Report()
    anl = data.reg("hrr_safety13.anl_selflimited_leu")
    th, out = we6_fast.solve()
    r = out[(1.50, "none")]
    i = int(r.P.argmax())
    k = kin()
    s_model = 0.5 * k.beta / k.Lam                    # the excess of 0.50 $
    s_anl = 1e3 / anl["period_ms"]                    # the published period
    rep.line("s0 E_m / P_max; 2 for every feedback proportional to the energy")
    rep.table(["case", "s0 1/s", "E to peak MJ", "P_max MW", "s0 E/P"],
              [["two-node model", s_model, r.E[i] / 1e6, r.P[i] / 1e6,
                s_model * r.E[i] / r.P[i]],
               ["ANL", s_anl, anl["e_peak_MJ"], anl["p_peak_MW"],
                s_anl * anl["e_peak_MJ"] / anl["p_peak_MW"]]],
              ["s", ".1f", ".2f", ".0f", ".2f"])
    w = we4_spert.solve()
    q = w["a"] * w["E"] / w["P"]
    for lo, hi in ((10, 20), (50, 220)):
        m = (w["a"] >= lo) & (w["a"] <= hi)
        rep.kv(f"SPERT, s0 {lo} to {hi} 1/s",
               f"{q[m].min():.2f} to {q[m].max():.2f}, mean {q[m].mean():.2f}, {m.sum()} tests")
    rep.line()
    c = data.reg("ch13.late_feedback_test")
    x = with_late_feedback(float(c["T_start_C"]), float(c["slope_dollar_per_C"]))
    rep.line("Test: extra feedback that starts at a chosen mean fuel temperature")
    rep.kv("start, slope (both assumed)", f"{c['T_start_C']:.0f} C, {c['slope_dollar_per_C']} $/K")
    rep.kv("power at the peak, ANL", f"{x['P']:.0f}, {anl['p_peak_MW']} MW")
    rep.kv("energy to the peak, ANL", f"{x['E']:.1f}, {anl['e_peak_MJ']} MJ")
    rep.kv("mean fuel temperature at the peak", x["Tf"], ".0f", "C")
    rep.kv("extra feedback at the peak", x["extra"], ".2f", "$")
    void = -void_table.solve()[0][0][3] / dollar()    # $ per % void, smallest void
    rep.kv("  the same as a void of the whole core", x["extra"] / void, ".2f", "%")
    rep.save("companion/ch13/expected/l_late.txt")


if __name__ == "__main__":
    main()
