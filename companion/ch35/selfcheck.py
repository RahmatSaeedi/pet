"""Numbers of the answers to the self-check questions of Chapter 35.
Output: expected/selfcheck.txt"""
import math
import common as c
from common import Report, m, data
import l_e_bladder as lb
import workflow as wf


def main():
    g, th = c.gamma_f18(), c.f18()["t_half_h"]
    tau = th / math.log(2.0)
    sn = data.reg("ch35.monitoring")["badge_reading_sigma_mSv"] * math.sqrt(2.0)
    lc = 1.645 * sn
    w = data.reg("ch35.workflow")
    r = Report()
    r.kv("kerma: 370 MBq at 2 m (uGy/h)", m.point_rate(g, 370.0, 2.0), ".2f")
    r.kv("integral: share after 6 h", math.exp(-6 / tau), ".3f")
    r.kv("integral: hours 3-5 over hours 1-3", math.exp(-2 / tau), ".3f")
    r.kv("levers: 2/3 time, 40 to 60 cm", 2 / 3 * (4 / 6) ** 2, ".3f")
    r.kv("levers: T 0.1, time x2, 40 to 30 cm", 0.1 * 2 * (4 / 3) ** 2, ".3f")
    e0 = g * 250 * tau * c.effective_per_kerma()
    r.kv("release: reference dose after 3 h (uSv)", e0 * math.exp(-3 / tau), ".1f")
    r.kv("release: delay for a factor 2 (min)", th * 60, ".1f")
    te = 1 / (1 / th + 1 / 3.0)
    r.kv("mird: T_eff with T_b 3 h (min)", te * 60, ".1f")
    par = dict(data.reg("ch35.bladder"))
    r.kv("bladder: first void 3 h over 1 h", lb.a_tilde_s(3.0, par) / lb.a_tilde_s(1.0, par), ".2f")
    r.kv("coeff: 200 MBq x 0.017 (mSv)", 200 * 0.017, ".2f")
    r.kv("patient: counts with start at 90 min over 60 min", math.exp(-0.5 / tau), ".3f")
    r.kv("intake: 2e5 Bq/m3, 0.5 h (kBq)", 2e5 * 1.2 * 0.5 / 1e3, ".0f")
    r.kv("intake: 100 kBq after 2 h, back to t = 0 (kBq)", 100 * math.exp(2 / tau), ".0f")
    pp = sum(x[3] for x in wf.per_task())
    r.kv("workflow: 5 patients a day (mSv/a)", pp * 5 * w["work_days"] / 1000 * c.effective_per_kerma(), ".1f")
    a = sum(x[3] for x in wf.per_task(shield_T=0.01, dist_scale=2.0))
    r.kv("workflow: syringe transmission 0.01 (uGy/patient)", a, ".2f")
    k = m.point_rate(g, 250.0, 0.3)
    import near_body as nb
    k2 = m.point_rate(g, 250.0 * math.exp(-1 / tau), 0.5) * nb.factor(0.5)
    r.kv("workflow: rate injecting, rate positioning (uGy/h), ratio", f"{k:.0f}  {k2:.0f}  {k / k2:.1f}", "")
    r.kv("sens: alpha x10, c x2 (mm)", math.log(5), ".2f")
    r.kv("robust: standard error, P 0.62, N 1e4", math.sqrt(0.62 * 0.38 / 1e4), ".4f")
    r.kv("monitor: L_C and L_D with half sigma (mSv)", f"{lc / 2:.3f} {lc:.3f}", "")
    r.kv("zeros: six zeros with no dose", 0.95 ** 6, ".3f")
    r.kv("zeros: sum 0.25 in units of its sigma", 0.25 / (sn * math.sqrt(12)), ".2f")
    r.kv("zeros: sum 0.10 as effective dose, front (mSv)", 0.10 / (c.hp10_per_kerma() / c.effective_per_kerma()), ".3f")
    r.kv("programme: 30 persons, expected above 3", 30 * m.lognormal_exceed(1.0, 2.2, 3.0), ".2f")
    r.save("companion/ch35/expected/selfcheck.txt")


if __name__ == "__main__":
    main()
