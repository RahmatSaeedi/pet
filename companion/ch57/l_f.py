r"""Lessons f-leak, f-class, f-exhaust, f-filter.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_f.py"""
import math
import common as c
import model as m
from homayoun.report import Report

CA = c.CAIR
V, dpT, nexp = CA["V_m3"], CA["test_dp_Pa"], c.N_LEAK
pct = CA["leak_pct_per_h_at_test"]

# ------------------------------------------------------------- f-leak
r = Report()
r.line("Leak law and pressure-decay test of the cell (A-1129; n: Chapter 51)")
# [start: leak]
C = m.leak_coeff(pct, V, dpT, nexp)                       # Q = C dp^n
kappa = c.P_ATM * C / V     # d dp/dt = -kappa dp^n
t_half = m.decay_time_to(dpT, dpT / 2, kappa, nexp)       # closed form
t_rk = m.decay_time_rk4(dpT, dpT / 2, kappa, nexp)        # numerical, same law
# [end: leak]
r.kv("leak at the test pressure", pct, ".2f", "%/h")
r.kv("exponent n (Chapter 51, A-1000)", nexp, ".2f")
r.kv("C in Q = C dp^n", C, ".4e", "m3/s/Pa^n")
r.kv("kappa = p_atm C / V", kappa, ".4e")
r.kv("time for 100 Pa to fall to 50 Pa, closed form", t_half, ".1f", "s")
r.kv("same, Runge-Kutta 4, step 0.05 s", t_rk, ".1f", "s")
r.kv("time for 100 Pa to fall to 10 Pa", m.decay_time_to(dpT, 10.0, kappa, nexp), ".0f", "s")
r.kv("what n = 1 would give for 100 -> 50 Pa", math.log(2) / (c.P_ATM * m.leak_coeff(pct, V, dpT, 1.0) / V), ".1f", "s")
dp_op = abs(c.P_CELL_PA)
r.line()
rows = []
for n_ in (0.5, nexp, 1.0):
    Cn = m.leak_coeff(pct, V, dpT, n_)
    q = m.leak_flow(Cn, dp_op, n_)
    rows.append([n_, m.pct_per_h(q, V), q * 3600 * 1000])
r.line(f"leak at the operating depression {dp_op:.2f} Pa (Chapter 51, A-1002):")
r.table(["n", "%/h", "L/h"], rows, [".2f", ".4f", ".2f"])
r.kv("inflow in the table (n = 0.65) as a share of the exhaust", 100 * rows[1][2] / 1000 / (m.exhaust_m3_s(V, c.ACH_CELL_H) * 3600), ".4f", "%")
if __name__ == "__main__":
    r.save(c.out("l_leak"))

# ------------------------------------------------------------- f-class
r = Report()
r.line("Leak bands and what a test pressure does to them (A-1139, A-1129)")
names, ups = c.CLS["band_names"], c.CLS["upper_pct_per_h"]
# [start: class]
def at_pressure(pct_meas, dp_meas, dp_new, n):
    return pct_meas * (dp_new / dp_meas) ** n
rows = []
for meas, dpm in ((0.30, 50.0), (0.35, 50.0), (0.45, 100.0), (0.55, 100.0)):
    p100 = at_pressure(meas, dpm, 100.0, nexp)
    rows.append([f"{meas:.2f} at {dpm:.0f} Pa", p100,
                 m.class_of(meas, ups, names),
                 m.class_of(p100, ups, names)])
# [end: class]
r.line("decade bands, %/h at the test pressure: " + ", ".join(f"{a} <= {u:g}" for a, u in zip(names, ups)))
r.table(["measured", "at 100 Pa %/h", "class as read", "class at 100 Pa"], rows, ["s", ".3f", "s", "s"])
r.line()
r.kv("the cell of the lessons: %/h at 100 Pa", pct, ".2f")
r.kv("its band", m.class_of(pct, ups, names))
r.kv("margin to the next band edge", ups[1] / pct, ".3f")
r.line("flow permitted at each band edge, cell of 0.72 m3, at 100 Pa (L/h):")
for a, u in zip(names, ups):
    r.line(f"  band {a}: {u / 100 * V * 1000:.2f} L/h")
dTK = c.PDM["dT_K"]
r.kv("apparent pressure change from dT in the test", c.P_ATM * dTK / 293.15, ".1f", "Pa")
r.kv("temperature steadiness needed for 1 % of the test dp", 1000 * 0.01 * dpT / (c.P_ATM / 293.15), ".2f", "mK")
if __name__ == "__main__":
    r.save(c.out("l_class"))

# ------------------------------------------------------------- f-exhaust
r = Report()
r.line("Exhaust of the cell: containment air against heat (A-1130)")
S = c.SVC
# [start: exhaust]
# m3/s at 60 per hour (Chapter 51)
Q_cont = m.exhaust_m3_s(V, c.ACH_CELL_H)
Q_heat = m.heat_flow_needed(S["electric_W"], S["rho_air"],
                            S["cp_air_J_kgK"], S["dT_allow_K"])
dT_at_cont = S["electric_W"] / (S["rho_air"] * S["cp_air_J_kgK"] * Q_cont)
ach_heat = Q_heat / V * 3600.0
# [end: exhaust]
r.kv("air change from Chapter 51", c.ACH_CELL_H, ".1f", "1/h")
r.kv("containment flow", Q_cont * 3600, ".1f", "m3/h")
r.kv("in-cell equipment heat", S["electric_W"], ".0f", "W")
r.kv("flow to hold a rise of " + f"{S['dT_allow_K']:g} K", Q_heat * 3600, ".1f", "m3/h")
r.kv("equivalent air change", ach_heat, ".0f", "1/h")
r.kv("ratio heat flow / containment flow", Q_heat / Q_cont, ".2f")
r.kv("rise at the containment flow", dT_at_cont, ".1f", "K")
r.line()
ph = c.printed_col("companion/ch32/expected/l_i_hotcell.txt", "peak photon power in the cell", 2)
r.kv("photon power of the sources (Chapter 32, peak)", ph, ".3e", "W")
r.kv("photon power as a share of the equipment heat", 100 * ph / S["electric_W"], ".2e", "%")
r.kv("1/e time of a release at the air change", 3600 / c.ACH_CELL_H, ".1f", "s")
r.kv("time to fall by 10^3 (well mixed)", 3600 / c.ACH_CELL_H * math.log(1000), ".0f", "s")
r.kv("time to fall by 10^3 at the heat flow", 3600 / ach_heat * math.log(1000), ".0f", "s")
if __name__ == "__main__":
    r.save(c.out("l_exhaust"))

# ------------------------------------------------------------- f-filter
r = Report()
r.line("The bed as a source: I-131 collected from the cell air (A-1131)")
F = c.FLT
nuc = "I-131"
lam = c.LAM(nuc)
A_week = c.BATCH_GBQ[nuc] * 1e9                           # Bq per weekly batch
# [start: filter]
# airborne feed, Bq/s
S_Bq_s = F["airborne_per_batch"] * A_week / (7 * 86400.0)
eta = 1.0 - 1.0 / c.DF_IODINE_BED   # bed capture, Chapter 51
T_s = F["years"] * 365.25 * 86400.0
A_acc = m.accumulated_activity(S_Bq_s, eta, lam, T_s)
A_eq = S_Bq_s * eta / lam
K_1m = A_acc * 1e-6 * c.GK(nuc) / F["housing_distance_m"] ** 2
# [end: filter]
r.kv("weekly batch (Chapter 32)", c.BATCH_GBQ[nuc], ".3f", "GBq")
r.kv("airborne feed", S_Bq_s, ".3f", "Bq/s")
r.kv("bed decontamination factor (Chapter 51)", c.DF_IODINE_BED, ".1f")
r.kv("capture share eta = 1 - 1/DF", eta, ".6f")
r.kv("mean life 1/lambda of I-131", 1 / lam / 86400.0, ".2f", "d")
r.kv("accumulated after the years of the register", A_acc * 1e-6, ".4f", "MBq")
r.kv("equilibrium S eta / lambda", A_eq * 1e-6, ".4f", "MBq")
r.kv("share of equilibrium reached", 100 * A_acc / A_eq, ".4f", "%")
r.kv("air kerma rate at the housing distance", K_1m, ".4e", "uGy/h")
# [start: owner]
f51 = c.AIRBORNE_51                       # Chapter 51, A-1009: read by name
f_old = 1e-4                              # this chapter's first, recalled value (retired)
A_eq_old = A_eq * f_old / f51
# [end: owner]
r.kv("airborne fraction read from Chapter 51 (A-1009)", f51, ".0e")
r.kv("this chapter's earlier recalled fraction (retired)", f_old, ".0e")
r.kv("equilibrium activity with the earlier fraction", A_eq_old * 1e-6, ".4f", "MBq")
r.kv("air kerma rate with the earlier fraction", K_1m * f_old / f51, ".4e", "uGy/h")
r.kv("ratio, Chapter 51 over the earlier fraction", f51 / f_old, ".1f")
rows = []
for f in (1e-4, 1e-3, 1e-2, 1e-1):
    row = [f]
    for mult in (1, 10, 100):
        S2 = f * A_week * mult / (7 * 86400.0)
        row.append(1e-6 * c.GK(nuc) * m.accumulated_activity(S2, eta, lam, T_s) / F["housing_distance_m"] ** 2)
    rows.append(row)
r.line()
r.line("air kerma rate uGy/h at the housing, by airborne share and activity factor:")
r.table(["airborne", "x1", "x10", "x100"], rows, [".0e", ".3e", ".3e", ".3e"])
DFb = 1.0 / (c.BYPASS + (1 - c.BYPASS) / c.DF_IODINE_BED)
r.line()
r.kv("bed DF with the bypass share of Chapter 51 (b = 1e-3)", DFb, ".1f")
r.kv("what leaves the bed per year, no bypass", S_Bq_s * (1 - eta) * 365.25 * 86400 * 1e-3, ".3f", "kBq")
r.kv("what leaves the bed per year, with bypass", S_Bq_s * (1 / DFb) * 365.25 * 86400 * 1e-3, ".3f", "kBq")
if __name__ == "__main__":
    r.save(c.out("l_filter"))
