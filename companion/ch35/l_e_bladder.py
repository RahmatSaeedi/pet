"""Lesson sec-ch35-e-bladder: bladder cumulated activity vs first void time;
plot data diagrams/data/ch35-bladder.csv. Output: expected/l_e_bladder.txt"""
import common as c
from common import Report, m, data
from homayoun.report import write_csv


URINE_KG = 0.200        # teaching value: urine in the bladder


# [start: solve]
def a_tilde_s(first_h, par):
    """Cumulated bladder activity per unit injected activity (Bq s per Bq)."""
    lam = m.LN2 / c.f18()["t_half_min"]                  # 1/min
    step = par["later_void_interval_h"]
    voids = [(first_h + step * i) * 60.0 for i in range(10)]
    a_min = m.bladder_cumulated(par["urinary_fraction"], par["rate_per_min"],
                                lam, voids, par["horizon_h"] * 60.0)
    return a_min * 60.0
# [end: solve]


def main():
    par = data.reg("ch35.bladder")
    p = c.f18()
    r = Report()
    r.kv("urinary fraction f", par["urinary_fraction"], ".2f")
    r.kv("biological rate k (1/min)", par["rate_per_min"], ".3f")
    r.kv("physical rate lambda (1/min)", m.LN2 / p["t_half_min"], ".5f")
    r.line()
    rows = []
    base = None
    for fv in par["first_void_h"]:
        a = a_tilde_s(fv, par)
        base = base or a
        rows.append([fv, a, a / base])
    r.table(["first void (h)", "A~ (Bq s/Bq)", "relative"], rows, [".1f", ".1f", ".2f"])
    a_max = a_tilde_s(24.0, par)    # no void inside the horizon but the last
    r.line()
    r.kv("never void (A~ to 24 h)", a_max, ".1f")
    # upper bound: all positron energy absorbed in the 50 g wall
    s_max = p["beta_frac"] * p["beta_mean_mev"] * m.MEV_J / par["wall_mass_kg"]
    d_icrp = data.reg("dose_coeff.fdg_bladder_wall_icrp128") * 1e-3 / 1e6   # Gy/Bq
    r.line()
    r.kv("S upper bound, wall 50 g (Gy/Bq s)", s_max, ".4e")
    for fv, a, _ in rows:
        r.kv(f"D upper bound, void {fv:.0f} h (mGy/MBq)", a * s_max * 1e9, ".3f")
    r.kv("ICRP 128 bladder wall (mGy/MBq)", d_icrp * 1e9, ".3f")
    for fv, a, _ in rows:
        r.kv(f"published wall dose / model dose, void {fv:.0f} h", d_icrp / (a * s_max), ".3f")
    r.line()
    r.line("on equal terms: voids at 3.5, 7, ... h (ICRP 128 as quoted by Kamp 2023)")
    p35 = dict(par, later_void_interval_h=3.5)
    a35 = a_tilde_s(3.5, p35)
    r.kv("A~ (Bq s/Bq)", a35, ".1f")
    r.kv("model dose, all positron energy in the wall (mGy/MBq)", a35 * s_max * 1e9, ".3f")
    r.kv("ICRP 128 / model", d_icrp / (a35 * s_max), ".3f")
    s_half = 0.5 * p["beta_frac"] * p["beta_mean_mev"] * m.MEV_J / URINE_KG
    r.kv("half the dose of 200 g of urine, S (Gy/Bq s)", s_half, ".3e")
    r.kv("S wall model / S half urine", s_max / s_half, ".2f")
    r.kv("inner face of the wall, every 3.5 h (mGy/MBq)", a35 * s_half * 1e9, ".3f")
    a2 = a_tilde_s(2.0, par)
    s_body = p["beta_frac"] * p["beta_mean_mev"] * m.MEV_J / 75.0
    a_body = p["t_half_s"] / m.LN2 - a2
    r.line("two source organs for one target, first void 2 h (mGy/MBq)")
    r.kv("  from the urine", a2 * s_half * 1e9, ".4f")
    r.kv("  from the rest of the body (decays, dose)", f"{a_body:.0f}  {a_body * s_body * 1e9:.4f}", "")
    r.line()
    # plot: Bl(t) for first void 2 h
    lam = m.LN2 / p["t_half_min"]
    k, f = par["rate_per_min"], par["urinary_fraction"]
    import math
    out = []
    for i in range(0, 361, 5):
        t = float(i)
        if t <= 120.0:
            bl = f * math.exp(-lam * t) * (1 - math.exp(-k * t))
        else:
            bl = f * math.exp(-lam * t) * (math.exp(-k * 120.0) - math.exp(-k * t))
        out.append([t / 60.0, bl])
    write_csv("diagrams/data/ch35-bladder.csv", ["t_h", "bladder_fraction"], out)
    r.line()
    r.line("first cycle only (0 -> 1 h): sensitivity to the excretion rate k")
    lam = m.LN2 / p["t_half_min"]
    rows = []
    for kv in (0.01, 0.03, 0.1, 1.0):
        rows.append([kv, m.bladder_cycle(par["urinary_fraction"], 1.0, kv, lam, 0.0, 60.0) * 60.0])
    lim = par["urinary_fraction"] * (1.0 - m.math.exp(-lam * 60.0)) / lam * 60.0
    r.table(["k (1/min)", "A~ cycle (Bq s/Bq)"], rows, [".2f", ".1f"])
    r.kv("limit k -> infinity", lim, ".1f")
    r.kv("k = 0.03 as share of the limit", rows[1][1] / lim, ".3f")
    r.save("companion/ch35/expected/l_e_bladder.txt")


if __name__ == "__main__":
    main()
