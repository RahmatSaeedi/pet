"""Plot data of the figures that no lesson program writes. Writes
diagrams/data/ch35-{levers,mird,release,alpha,sens,scan,period}.csv"""
import math
import common as c
from common import m, data
from homayoun.report import write_csv
import alara_opts as ao
import l_e_patient as lp
import l_f_alara as la
import l_g_period as lg


def main():
    g, th = c.gamma_f18(), c.f18()["t_half_h"]
    p = data.reg("ch35.lever_task")
    L = p["line_length_cm"] / 100.0
    rows = []
    for i in range(0, 61):
        d = 0.01 * 10 ** (i / 30.0)
        rows.append([100 * d, m.point_rate(g, 250.0, d) / 1e3, m.line_rate(g, 250.0, L, d) / 1e3])
    write_csv("diagrams/data/ch35-levers.csv", ["d_cm", "point", "line"], rows)
    lam = m.LN2 / th
    write_csv("diagrams/data/ch35-mird.csv", ["t_h", "phys", "eff"],
              [[0.1 * i, math.exp(-lam * 0.1 * i), math.exp(-(lam + m.LN2 / 2.0) * 0.1 * i)] for i in range(0, 121)])
    d0 = m.integrated_dose(g, 250.0, th, 1.0, 0.0, None) * c.effective_per_kerma()
    write_csv("diagrams/data/ch35-release.csv", ["t_h", "half", "one", "two"],
              [[0.2 * i] + [d0 * math.exp(-lam * 0.2 * i) / r ** 2 for r in (0.5, 1.0, 2.0)] for i in range(0, 61)])
    rows = []
    for i in range(0, 113):
        t = 0.05 * 10 ** (i / 20.0)
        rows.append([t] + [1.0 - math.exp(-m.LN2 * t / h) for h in (data.half_life("F-18", "d"), data.half_life("Ge-68", "d"), 1e4)])
    write_csv("diagrams/data/ch35-intake.csv", ["t_d", "f18", "ge68", "slow"], rows)
    opts, _, crf = ao.options()
    rows = []
    for i in range(0, 81):
        a = 10 ** (3.5 + i / 20.0)
        rows.append([a] + [(o["annual"] + a / 1000.0 * o["S_pmSv"]) / 1000.0 for o in opts])
    write_csv("diagrams/data/ch35-alpha.csv", ["alpha", "none", "w1", "w2", "w3"], rows)
    av = data.reg("ch35.alara_value")
    cy = la.C_CAPITAL_PER_MM * crf
    write_csv("diagrams/data/ch35-sens.csv", ["mu", "t"],
              [[0.02 * i, m.optimum_thickness(av["alpha_per_person_Sv"], 0.072, 0.02 * i, cy)] for i in range(16, 151)])
    pp = data.reg("ch35.patient_protocol")
    tau = m.tau_h(th) * 60.0
    ref = 250.0 * lp.weighted_window(tau, pp["uptake_min"], pp["acquisition_min"])
    write_csv("diagrams/data/ch35-scan.csv", ["A", "t"],
              [[a, lp.scan_time_for(float(a), ref, tau, pp["uptake_min"])] for a in range(80, 401, 5)])
    s0 = data.reg("ch35.monitoring")["badge_reading_sigma_mSv"]
    write_csv("diagrams/data/ch35-period.csv", ["true_a"] + [f"n{n}" for n in (12, 4, 1)],
              [[0.02 * i] + [lg.recorded_per_year(0.02 * i, n, s0)[0] for n in (12, 4, 1)] for i in range(0, 61)])


if __name__ == "__main__":
    main()
