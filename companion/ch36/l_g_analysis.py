"""Lesson sec-ch36-g-analysis: what a deterministic safety analysis does with
its inputs: the 1.50 $ benchmark ramp WITH the benchmark scram, peak power
against the scram delay and against the feedback scale. Chapter 13's
simulate (Chapter 12 matrix inside). The ANL peak is the register's.
Output: expected/l_g_analysis.txt"""
from dataclasses import replace
import common as c
from common import Report, data, m


# [start: solve]
def run(delay, scale, worth_dollar=None, rd=1.5):
    c13, m13 = c.ch13_common(), c.ch13_model()
    D = c.beta_eff()
    T = float(data.reg("hrr_kin12.tr_fast_ramp_time"))
    P0 = float(data.reg("hrr_kin12.tr_initial_power"))
    sc = c13.bench_scram()
    sc = replace(sc, delay=delay)
    if worth_dollar is not None:
        sc = replace(sc, worth=worth_dollar * D)
    opts = c13.solver_opts()
    opts["max_step"] = 1.0e-3
    res = m13.simulate(c13.kin(), c13.thermal(), c13.feedback(scale, scale),
                       P0, 1.2, rho_ext=m13.ramp(rd * D / T, rho_max=rd * D),
                       scram=sc, **opts)
    i = int(res.P.argmax())
    return res.P[i] / 1e6, res.E[i] / 1e6
# [end: solve]


def main():
    a150 = data.reg("hrr_kin12.anl_fast_leu_150")
    r = Report()
    # the owner (Chapter 37) computes the protected-ramp peak; read its key
    base = c.hv(37, "ria.fast_1p50.peak_MW")
    r.kv("ANL peak, scram, 1.50 $ (register)", a150["p_peak_MW"], ".1f", "MW")
    r.kv("model peak (Chapter 37 key ria.fast_1p50.peak_MW)", base, ".1f", "MW")
    r.kv("model / ANL (base: ANL)", base / a150["p_peak_MW"], ".3f")
    r.line()
    rows = []
    for d in (0.0125, 0.025, 0.05):
        pk, e = run(d, 1.0)
        rows.append([d * 1e3, pk, pk / base, e])
    r.table(["delay ms", "peak MW", "peak / base", "E peak MJ"], rows,
            [".1f", ".1f", ".3f", ".3f"])
    r.line()
    rows = []
    for s in (0.5, 1.0, 1.5):
        pk, e = run(0.025, s)
        rows.append([s, pk, pk / base, e])
    r.table(["fb scale", "peak MW", "peak / base", "E peak MJ"], rows,
            [".1f", ".1f", ".3f", ".3f"])
    r.line()
    rows = []
    for w in (8.0, 10.0):
        pk, e = run(0.025, 1.0, worth_dollar=w)
        rows.append([w, pk, pk / base, e])
    r.table(["scram $", "peak MW", "peak / base", "E peak MJ"], rows,
            [".1f", ".1f", ".3f", ".3f"])
    r.save(c.out("l_g_analysis"))


if __name__ == "__main__":
    main()
