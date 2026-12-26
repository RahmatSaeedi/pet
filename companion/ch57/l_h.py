r"""Lessons h-decon, h-access, h-avail.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_h.py"""
import math
import common as c
import model as m
from homayoun.report import Report

nuc = "I-131"

# ------------------------------------------------------------- h-decon
r = Report()
r.line("Residual surface activity after wiping: kerma at the worker (A-1134)")
Dc = c.DEC
# [start: decon]
A_Bq = Dc["surface_Bq_cm2"] * Dc["area_m2"] * 1e4
A_MBq = A_Bq * 1e-6
K_pt = m.kerma_rate(A_MBq, c.GK(nuc), Dc["distance_m"])   # point stand-in
R = m.disc_radius(Dc["area_m2"])
# uniform disc, exact
K_disc = K_pt * m.disc_over_point(R, Dc["distance_m"])
after = {"stainless": c.DF_STAINLESS, "bare concrete": c.DF_CONCRETE}
# [end: decon]
r.kv("surface level before wiping", Dc["surface_Bq_cm2"], ".0f", "Bq/cm2")
r.kv("area", Dc["area_m2"], ".2f", "m2")
r.kv("activity on the surface", A_MBq, ".1f", "MBq")
r.kv("equal-area disc radius", R, ".4f", "m")
r.kv("kerma, point stand-in, 1 m", K_pt, ".4f", "uGy/h")
r.kv("kerma, uniform disc, 1 m", K_disc, ".4f", "uGy/h")
r.kv("point over disc", K_pt / K_disc, ".4f")
r.line()
rows = []
for d_ in (0.5, 1.0, 2.0):
    rows.append([d_, m.disc_over_point(R, d_), 100 * (1 / m.disc_over_point(R, d_) - 1)])
r.table(["d m", "disc/point", "point high %"], rows, [".1f", ".4f", ".2f"])
r.line()
r.line("after 8 wiping cycles (Chapter 44 keys decon.df8_*):")
r.table(["finish", "DF", "kerma uGy/h", "left %"], [[k, v, K_disc / v, 100.0 / v] for k, v in after.items()],
        ["s", ".2f", ".5f", ".3f"])
r.kv("stainless against bare concrete", c.DF_STAINLESS / c.DF_CONCRETE, ".1f", "x lower")
r.kv("waiting that equals the stainless DF (I-131)", m.wait_time_h(c.DF_STAINLESS, 1.0, c.T12(nuc)) / 24, ".1f", "d")
r.kv("waiting that equals the concrete DF (I-131)", m.wait_time_h(c.DF_CONCRETE, 1.0, c.T12(nuc)) / 24, ".2f", "d")
if __name__ == "__main__":
    r.save(c.out("l_decon"))

# ------------------------------------------------------------- h-access
r = Report()
r.line("Waiting before entry: residual activity in the cell (A-1135)")
Ac = c.ACC
rows = []
# [start: access]
for n in ("F-18", "Cu-64", "Lu-177", "I-131"):
    K0 = m.kerma_rate(Ac["residual_GBq"] * 1000.0, c.GK(n), Ac["distance_m"])
    lam_h = c.LAM(n) * 3600.0
    t_w = m.wait_time_h(K0, Ac["entry_target_uGy_h"], c.T12(n))
    dose = m.kerma_decayed_integral(Ac["entry_target_uGy_h"], lam_h,
                                    Ac["stay_h"])
    rows.append([n, c.T12(n) / 3600.0, K0, t_w, t_w / 24.0, dose])
# [end: access]
r.kv("residual activity", Ac["residual_GBq"], ".2f", "GBq")
r.kv("distance", Ac["distance_m"], ".2f", "m")
r.kv("entry comparator", Ac["entry_target_uGy_h"], ".1f", "uGy/h")
r.kv("stay", Ac["stay_h"], ".1f", "h")
r.table(["nuclide", "T1/2 h", "K0 uGy/h", "wait h", "wait d", "stay uGy"], rows, ["s", ".1f", ".1f", ".1f", ".2f", ".2f"])
r.line()
for n, row in zip(("F-18", "Cu-64", "Lu-177", "I-131"), rows):
    r.kv(f"{n} wait in half-lives", row[3] / row[1], ".2f")
r.kv("stay dose against comparator x stay (F-18)", rows[0][5] / (Ac["entry_target_uGy_h"] * Ac["stay_h"]), ".4f")
r.kv("stay dose against comparator x stay (I-131)", rows[3][5] / (Ac["entry_target_uGy_h"] * Ac["stay_h"]), ".5f")
for lab, df in (("stainless", c.DF_STAINLESS), ("bare concrete", c.DF_CONCRETE)):
    K_after = rows[3][2] / df
    w_after = m.wait_time_h(K_after, Ac["entry_target_uGy_h"], c.T12("I-131")) if K_after > Ac["entry_target_uGy_h"] else 0.0
    r.kv(f"I-131 wait after cleaning, {lab}", w_after / 24.0, ".1f", "d")
if __name__ == "__main__":
    r.save(c.out("l_access"))

# ------------------------------------------------------------- h-avail
r = Report()
r.line("Availability of one cell from its parts, and what entry adds (A-1136)")
RL = c.REL
a_i = [m.avail(f, t) for f, t in zip(RL["mtbf_h"], RL["mttr_h"])]
# [start: avail]
A_cell = m.series_availability(a_i)
wait = {n: next(q[3] for q in rows if q[0] == n) for n in ("F-18", "I-131")}
res = {}
for n in ("F-18", "I-131"):
    wait_p = wait[n] * c.CAP["week_hours"] / 168.0      # programme hours
    eff = [t + p * wait_p for t, p in zip(RL["mttr_h"], RL["needs_entry"])]
    res[n] = m.series_availability(
        [m.avail(f, e) for f, e in zip(RL["mtbf_h"], eff)])
# [end: avail]
r.table(["part", "MTBF h", "MTTR h", "avail", "entry share"],
        [[nm, f, t, a, p] for nm, f, t, a, p in zip(RL["names"], RL["mtbf_h"], RL["mttr_h"], a_i, RL["needs_entry"])],
        ["s", ".0f", ".0f", ".5f", ".1f"])
r.line()
r.kv("series availability of the cell", A_cell, ".5f")
r.kv("unavailability", 1 - A_cell, ".5f")
r.kv("expected lost hours per 2000 scheduled", 2000 * (1 - A_cell), ".1f", "h")
for n in ("F-18", "I-131"):
    r.kv(f"{n} residual: entry wait, calendar; programme", f"{wait[n]:.1f}; {wait[n] * c.CAP['week_hours'] / 168.0:.1f}", "", "h")
    r.kv(f"{n} residual: availability with entry", res[n], ".5f")
    r.kv(f"{n} residual: lost hours per 2000", 2000 * (1 - res[n]), ".1f", "h")
r.kv("independent spare, two cells, one needed", m.prob_at_least(1, 2, A_cell), ".6f")
r.kv("independent spare, three cells, two needed", m.prob_at_least(2, 3, A_cell), ".5f")
r.kv("two cells, both needed", A_cell ** 2, ".5f")
if __name__ == "__main__":
    r.save(c.out("l_avail"))
