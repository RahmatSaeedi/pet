r"""Worked examples of Chapter 61.  Every number of a hand calculation in the text is printed here.
Raw strings only.  Run from the project root: python -X utf8 companion/ch61/we.py"""
import math

import common as c
import lessons as s
import model as m
import puzzle as z

T, G, HK, RO, SH = c.T_F_MIN, c.GAMMA["F-18"], c.PK["H_per_K"], c.PK["R_out_cm"] / 100, c.values("shell")
two = s.two


def second_vial(n=9, gap=22.5, first=30.0, dose=250.0):
    q = dict(road=0.0, prep=first, gap=gap, n=n, dose=dose, T=T, margin=20.0)
    return q, z.need(q)


def cat(s_, ti):
    b, t = c.CT["surface_bounds_mSv_h"], c.CT["TI_bounds"]
    return sum(s_ > x for x in b), sum(ti > x for x in t)


if __name__ == "__main__":
    r = c.Report()
    r.line("== we1: three packages, readings, invented category table")
    tot = 0.0
    for i, (sf, k) in enumerate(((0.35, 0.0042), (0.52, 0.036), (2.1, 0.052)), 1):
        ti = 100 * k
        up = math.ceil(round(ti * 10, 6)) / 10
        tot += up
        r.kv(f"package {i}: index; rounded up; category by surface, by index", f"{ti:.2f}; {up:.1f}; {cat(sf, ti)}", "", "")
    r.kv("sum", tot, ".1f")
    r.line("== we2: the second delivery of the imaging department comes late")
    q, A = second_vial()
    r.kv("activity on arrival, no margin", A, ".0f", "MBq")
    x = two(22.5)
    r.kv("ratio of two patients; S_9 ... S_5", f"{x:.4f}; " + ", ".join(f"{sum(x ** i for i in range(k)):.3f}" for k in range(9, 4, -1)), "", "")
    r.kv("delays at which appointments go", ", ".join(f"{t:.1f}" for t in z.thresholds(q)), "", "min")
    for d in (10, 30, 60):
        r.kv(f"{d} min late: served, slide", str(z.served_one(A, 0, d, q)), "", "")
    r.kv("activity for 30 min of margin", A * two(30), ".0f", "MBq")
    r.kv("on arrival with the 15 percent of Chapter 60", 1.15 * A, ".0f", "MBq")
    r.line("== we3: vans and lead pots of the campus")
    occ = {k: c.DSP["load_van_min"] + 2 * c.HOSP[k][1] + c.DSP["unload_min_per_stop"] for k in ("h_a", "h_b", "h_c")}
    r.kv("minutes away", ", ".join(f"{v:.0f}" for v in occ.values()) + f"; sum {sum(occ.values()):.0f}", "", "")
    a = c.FL["van_availability"]
    be = c.REL_BETA
    r.kv("three of three; three of four", f"{a ** 3:.4f}; {m.binom_at_least(4, 3, a):.4f}", "", "")
    qi = (1 - a) * (1 - be)
    qc = (1 - a) * be
    r.kv("common cause 0.1 of the 0.05: three of four", (1 - qc) * m.binom_at_least(4, 3, 1 - qi), ".4f")
    r.kv("days of 250 short: independent; with common cause", f"{250 * (1 - m.binom_at_least(4, 3, a)):.1f}; {250 * (1 - (1 - qc) * m.binom_at_least(4, 3, 1 - qi)):.1f}", "", "")
    r.kv("Binomial(6, 1/2), at most 4, 5", f"{1 - 7 / 64:.4f}, {1 - 1 / 64:.4f}", "", "")
    r.line("== we4: driver to hospital C, two seats, 30 mm of lead")
    AC = s.vial_at(4) * two(160)
    f = SH["30"]["far"]
    for dc in (1.5, 0.8):
        d = RO + dc
        k0 = G * AC * f * 0.9 / d ** 2
        r.kv(f"{dc} m: start rate; dose of 160 min", f"{k0:.3f} uGy/h; {m.trip_dose_uGy(G, AC, f * 0.9, d, 160, c.LAM_F):.3f} uGy", "", "")
    r.kv("activity on leaving", AC, ".0f", "MBq")
    r.kv("narrow beam only, 1.5 m", m.trip_dose_uGy(G, AC, SH["30"]["narrow"] * 0.9, RO + 1.5, 160, c.LAM_F), ".3f", "uGy")
    r.kv("ratio of the seats", ((RO + 1.5) / (RO + 0.8)) ** 2, ".3f")
    r.line("== we5: second supplier, p = 0.05, 12 patients")
    BK, W = c.BK, c.WE
    p1, p2, be, n = W["p_main_day_alt"], BK["p_backup_day"], BK["beta_common"], W["patients_alt"]
    pb, po = s.one_source_fails(p1, p2, be)
    r.kv("days in 250: only the main source; both; sum", f"{250 * po:.2f}; {250 * pb:.2f}; {250 * (po + pb):.2f}", "", "")
    r.kv("both fail; without common cause", f"{pb:.5f}; {p1 * p2:.5f}", "", "")
    for Ld, ret in zip(BK["lead_min"], BK["retainer_units_per_year"]):
        lo = m.lost_slots(Ld, BK["first_slot_min"], BK["slot_min"], n)
        la, bo = 250 * po * lo, 250 * pb * n
        l0, b0 = 250 * p1 * (1 - p2) * lo, 250 * p1 * p2 * n
        r.kv(f"lead {Ld:.0f}: slots; late; both; price; sum", f"{lo}; {la:.1f}; {bo:.1f}; {ret:.0f}; {la + bo + ret:.1f}; sum without a common cause {l0 + b0 + ret:.1f}", "", "")
    r.kv("no backup", 250 * p1 * n, ".0f")
    r.save(c.out("we"))
