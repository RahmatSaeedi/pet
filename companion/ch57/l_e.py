r"""Lessons e-window, e-brown, e-manip, e-glove.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_e.py"""
import math
import common as c
import model as m
from homayoun.report import Report

d, P = c.D_OP, c.P_T
muPb, muGl = c.mu_total("lead"), c.mu_total("lead_glass")
W_ap, H_ap, e_eye = c.WIN["aperture_W_m"], c.WIN["aperture_H_m"], c.WIN["eye_distance_m"]

# ------------------------------------------------------------- e-window
r = Report()
r.line("Window: glass thickness, mass and field of view (A-1125)")
rows = []
# [start: window]
for n in ("Lu-177", "I-131"):
    kept, _ = c.weights(n)
    T = m.required_T(P, c.BATCH_GBQ[n] * 1000.0, c.GK(n), d)
    x_pb = m.thickness_for(T, kept, muPb)   # lead wall, every line
    x_gl = m.thickness_for(T, kept, muGl)   # glass, every line
    E1 = max(kept, key=lambda t: t[1])[0]
    # equivalence at one energy
    x_one = m.glass_for_equivalent(x_pb, muPb(E1), muGl(E1))
    rows.append([n, 10 * x_pb, 10 * x_gl, 10 * x_one, x_gl / x_pb])
# [end: window]
r.table(["nuclide", "Pb mm", "glass mm", "one-E glass", "glass/Pb"], rows, ["s", ".2f", ".1f", ".1f", ".2f"])
r.line()
rho_g, rho_p = c.RHO["lead_glass"], c.RHO["lead"]
for n, row in zip(("Lu-177", "I-131"), rows):
    t = row[2] / 10.0
    pane = W_ap * H_ap * t / 100.0 * rho_g * 1e3
    r.kv(f"{n} glass areal mass", rho_g * t * 10, ".0f", "kg/m2")
    r.kv(f"{n} lead areal mass, same transmission", rho_p * row[1], ".0f", "kg/m2")
    r.kv(f"{n} glass pane stack mass ({W_ap} x {H_ap} m)", pane, ".1f", "kg")
    r.kv(f"{n} with frame share {c.WIN['frame_mass_share']}", pane / (1 - c.WIN["frame_mass_share"]), ".1f", "kg")
    r.kv(f"{n} one pane of {c.WIN['n_panes']}", pane / c.WIN["n_panes"], ".1f", "kg")
    a_plain = m.window_view_half_angle_deg(W_ap, t / 100.0, e_eye)
    a_taper = m.tapered_half_angle_deg(W_ap, t / 100.0, e_eye, c.WIN["taper_deg"])
    r.kv(f"{n} half angle, plain opening", a_plain, ".2f", "deg")
    r.kv(f"{n} half angle, tapered opening", a_taper, ".2f", "deg")
    r.kv(f"{n} half angle, no thickness (t=0)", m.window_view_half_angle_deg(W_ap, 0.0, e_eye), ".2f", "deg")
if __name__ == "__main__":
    r.save(c.out("l_window"))

# ------------------------------------------------------------- e-brown
r = Report()
r.line("Darkening of the glass: dose at the inner face (A-1126)")
kap, dd = c.BRN["kappa_per_Gy"], c.BRN["dose_distance_m"]
hrs = c.BRN["hours_per_week"] * c.BRN["weeks_per_year"]
rows = []
# [start: brown]
for lab, n, gbq in (("I-131 batch", "I-131", c.BATCH_GBQ["I-131"]),
                    ("Lu-177 batch", "Lu-177", c.BATCH_GBQ["Lu-177"]),
                    ("F-18 100 GBq", "F-18", 100.0)):
    # Gy/h at the inner face
    K_h = m.kerma_rate(gbq * 1000.0, c.GK(n), dd) * 1e-6
    D_y = K_h * hrs
    loss = 100 * (1 - m.darkening_transmittance(kap, D_y))
    rows.append([lab, K_h * 1e3, D_y, loss,
                 m.dose_years_to(kap, 0.8, D_y)])
# [end: brown]
r.kv("e-folding dose 1/kappa", 1 / kap, ".0f", "Gy")
r.kv("hours of source in the cell per year", hrs, ".0f", "h")
r.table(["case", "mGy/h", "Gy/year", "loss %/yr", "yr to T=0.8"], rows, ["s", ".3f", ".2f", ".3f", ".0f"])
r.line()
D80 = -math.log(0.8) / kap
r.kv("dose that leaves 80 % of the light", D80, ".1f", "Gy")
for lab, n, gbq in (("I-131", "I-131", 1.0),):
    K1 = m.kerma_rate(1000.0, c.GK(n), dd) * 1e-6 * hrs     # Gy/year per GBq
    r.kv("activity for a 5-year life to T=0.8 (I-131)", D80 / 5 / K1, ".0f", "GBq")
    r.kv("activity for a 1-year life to T=0.8 (I-131)", D80 / K1, ".0f", "GBq")
r.kv("moving the glass 0.4 -> 0.6 m cuts the dose by", (0.6 / 0.4) ** 2, ".3f")
r.kv("exact loss after 1 yr (I-131) against kappa D", rows[0][3], ".4f", "%")
r.kv("kappa D itself", 100 * kap * rows[0][2], ".4f", "%")
if __name__ == "__main__":
    r.save(c.out("l_brown"))

# ------------------------------------------------------------- e-manip
r = Report()
r.line("Manipulator: reach, floor coverage, payload (A-1127)")
Wc, Dc = c.BOX["inner_W_m"], c.BOX["inner_D_m"]
wall = c.MAN["wall_mm"] / 1000.0
piv = [Wc / 4, 3 * Wc / 4]
# [start: manip]
rows = []
for R in (0.6, 0.75, 0.9, 1.05, 1.2):
    f1 = m.reach_fraction(Wc, Dc, wall, R, piv[:1], n=200)
    f2 = m.reach_fraction(Wc, Dc, wall, R, piv, n=200)
    rows.append([R, 100 * f1, 100 * f2,
                 m.payload_at(R, c.MAN["payload_kg"],
                              c.MAN["payload_at_reach_m"])])
# [end: manip]
r.kv("cell floor", f"{Wc} x {Dc} m", "")
r.kv("pivot sits behind the inner face by", wall / 2 * 1000, ".0f", "mm")
r.table(["reach m", "one arm %", "two arms %", "payload kg"], rows, [".2f", ".1f", ".1f", ".2f"])
r.line()
r.kv("moment capacity m g r", c.MAN["payload_kg"] * 9.80665 * c.MAN["payload_at_reach_m"], ".2f", "N m")
r.kv("deepest point of the floor reachable by one arm at 0.9 m", math.sqrt(0.9 ** 2 - 0) - wall / 2, ".3f", "m")
r.kv("reach to the far corners, two arms", math.hypot(Wc / 4, Dc + wall / 2), ".3f", "m")
r.kv("reach to the far corner, one arm", math.hypot(3 * Wc / 4, Dc + wall / 2), ".3f", "m")
r.kv("boot replacements per year", 12.0 / c.MAN["boot_life_months"], ".2f")
if __name__ == "__main__":
    r.save(c.out("l_manip"))

# ------------------------------------------------------------- e-glove
r = Report()
r.line("Gloves: failures, hole inflow, age replacement (A-1128)")
G = c.GLV
lam = G["failure_per_glove_per_month"]
lam_tot = G["n_gloves"] * lam
dp = abs(c.P_CELL_PA)
# [start: glove]
mean_life = 1.0 / lam                                   # months, one glove
k = G["weibull_shape"]
eta = m.weibull_eta_from_mean(mean_life, k)
rows = []
for T in G["replace_months"]:
    rows.append([T, m.poisson_none(lam_tot, T), lam_tot * 12.0,
                 12 * m.age_replacement_rate(T, eta, k) * G["n_gloves"],
                 12 * G["n_gloves"] / T])
# [end: glove]
r.kv("glove mean life 1/lambda", mean_life, ".1f", "months")
r.kv("Weibull scale eta (same mean, shape " + str(k) + ")", eta, ".2f", "months")
r.table(["T mo", "P(none in set)", "const /yr", "wear-out /yr", "swaps /yr"], rows,
        [".1f", ".4f", ".3f", ".4f", ".1f"])
r.line()
v, Q = m.inflow_through_hole(dp, G["hole_mm2"] * 1e-6, Cd=c.CD)
r.kv("cell pressure from Chapter 51 (A-1002)", c.P_CELL_PA, ".2f", "Pa")
r.kv("speed through the hole sqrt(2 dp/rho)", v, ".2f", "m/s")
r.kv("flow through one 1 mm2 hole", Q * 3600 * 1000, ".2f", "L/h")
Qex = m.exhaust_m3_s(c.CAIR["V_m3"], c.ACH_CELL_H)
r.kv("exhaust of the 0.72 m3 cell at 60 per hour", Qex * 3600, ".1f", "m3/h")
r.kv("hole flow as a share of the exhaust", 100 * Q / Qex, ".4f", "%")
r.kv("same hole, isolator at +50 Pa, outflow", m.inflow_through_hole(G["isolator_dp_Pa"], G["hole_mm2"] * 1e-6, Cd=c.CD)[1] * 3600 * 1000, ".2f", "L/h")
r.kv("expected failures per year, whole set (const)", lam_tot * 12, ".3f")
if __name__ == "__main__":
    r.save(c.out("l_glove"))
