"""Plot data of Chapter 36 figures (diagrams/data/ch36-*.csv), from the
chapter's own model and register. Output: expected/figdata.txt"""
from dataclasses import replace
import math
import numpy as np
import common as c
from common import Report, data, m
from homayoun.report import write_csv
import l_c_functions as lf
import l_e_dec as ld

D = "diagrams/data/ch36-"
DAY = 86400.0


def risk_data():
    s = c.a36("risk_scenarios")
    C = np.logspace(-4, 4, 41)
    r0 = m.risk(s["freq_per_a"][1], s["dose_mSv"][1])
    return r0, [(x, m.iso_risk_frequency(r0, x)) for x in C], \
        list(zip(s["dose_mSv"], s["freq_per_a"]))


def pulses():
    """1.50 $ ramp in 0.5 s from 1 W, with and without the benchmark scram."""
    c13, m13 = c.ch13_common(), c.ch13_model()
    B = c.beta_eff()
    T = float(data.reg("hrr_kin12.tr_fast_ramp_time"))
    P0 = float(data.reg("hrr_kin12.tr_initial_power"))
    opts = c13.solver_opts()
    opts["max_step"] = 1.0e-3
    out = []
    t = np.linspace(0.55, 0.8, 251)
    for sc in (None, c13.bench_scram()):
        kw = {"scram": sc} if sc is not None else {}
        res = m13.simulate(c13.kin(), c13.thermal(), c13.feedback(1.0, 1.0),
                           P0, 0.85, rho_ext=m13.ramp(1.5 * B / T, rho_max=1.5 * B),
                           **kw, **opts)
        out.append(np.interp(t, res.t, res.P) / 1e6)
    return list(zip(t, out[0], out[1]))


def main():
    r0, line, pts = risk_data()
    write_csv(D + "risk-line.csv", ["C_mSv", "f_per_a"], line)
    write_csv(D + "risk-points.csv", ["C_mSv", "f_per_a"], pts)
    a = c.a36("reliability")
    u1 = a["u1_per_demand"]
    write_csv(D + "ccf.csv", ["beta", "one_oo_two", "two_oo_three", "one_train"],
              [(x, m.one_oo_two_unavail(u1, x), m.two_oo_three_unavail(u1, x), u1)
               for x in np.linspace(0.0, 0.2, 41)])
    # share of decay heat after the benchmark scram
    t = [float(x) for x in np.logspace(-1, 3, 60)]
    n, d = lf.scram_table(t)
    write_csv(D + "share.csv", ["t", "fission", "decay"],
              [(x, 100 * max(a_, 1e-9), 100 * b_) for x, a_, b_ in zip(t, n, d)])
    # decay heat of three reactors, kW
    w = c.ch22()
    tt = np.logspace(0, 7, 71)
    q = w.ratio(tt)
    write_csv(D + "decay.csv", ["t", "low", "hrr", "ref"],
              [(x, y * 1e2, y * 1e4, y * 3e6) for x, y in zip(tt, q)])
    # what is left after stopping: F-18 against the core decay heat
    lam = math.log(2) / data.half_life("F-18", "s")
    th = np.linspace(0.0, 48.0, 97)
    q0 = float(w.ratio([0.0])[0])
    qq = w.ratio(np.maximum(th * 3600.0, 1e-3)) / q0
    write_csv(D + "remain.csv", ["h", "f18", "core"],
              [(x, 100 * math.exp(-lam * x * 3600), 100 * y)
               for x, y in zip(th, qq)])
    # defence levels with a shared cause
    o = c.a36("organisational_factor")
    write_csv(D + "levels.csv", ["beta", "P", "P2"],
              [(b, m.levels_failure(o["p_levels"], b, o["p_org"]),
                m.levels_failure([0.1, 0.001, 0.01, 0.1], b, o["p_org"]))
               for b in np.logspace(-7, -0.7, 60)])
    # pool temperature
    p = ld.pool()
    MC = p["rho"] * p["V"] * p["cp"]
    td = np.linspace(0.0, 130.0, 261)
    rows = []
    for x in td:
        rows.append([x] + [min(100.0, p["T0"] + ld.energy_at(x * DAY, k, rk) / MC)
                           for _, k, rk in ld.CASES])
    write_csv(D + "pool.csv", ["d", "one", "eq", "one_rack", "eq_rack"], rows)
    write_csv(D + "heat.csv", ["d", "one"],
              [(x, ld.energy_at(x * DAY, "one") / 1e9) for x in td])
    # water above the core top: heat first, then boil; or boil from the start
    Eh, A = ld.heat_needed(p), p["rho_b"] * p["A"] * p["hfg"]
    rows = []
    for x in td[td <= 100.0]:
        E = ld.energy_at(x * DAY, "eq", True)
        rows.append([x, p["above_core"] - max(0.0, E - Eh) / A,
                     p["above_core"] - E / A])
    write_csv(D + "level.csv", ["d", "heatfirst", "boilall"], rows)
    # decay energy in seconds of full power
    tt = np.logspace(1, 7.1, 62)
    write_csv(D + "fps.csv", ["t", "one", "eq"],
              [(x, ld.energy_at(x, "one") / c.P_NOM, ld.energy_at(x, "eq") / c.P_NOM)
               for x in tt])
    # standby: sawtooth over three yearly tests
    lam, T = a["lam_du_per_h"], 8760.0
    saw = []
    for k in range(3):
        for f in np.linspace(0, 1, 11):
            saw.append((12 * (k + f), 100 * (1 - math.exp(-lam * f * T))))
    write_csv(D + "standby.csv", ["month", "q"], saw)
    pu = pulses()
    write_csv(D + "pulse.csv", ["t", "noscram", "scram"], pu)
    r = Report()
    r.kv("equal-risk level of the line", r0, ".1e", "mSv/a")
    r.kv("pulse peaks, no scram and scram",
         f"{max(x[1] for x in pu):.0f}, {max(x[2] for x in pu):.0f}", "", "MW")
    i = next(k for k in range(len(t)) if d[k] > n[k])
    r.kv("decay heat passes fission power near", t[i], ".1f", "s")
    r.save(c.out("figdata"))


if __name__ == "__main__":
    main()
