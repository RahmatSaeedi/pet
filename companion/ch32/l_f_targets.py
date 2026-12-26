"""Lesson f: an irradiated capsule as a photon source. EOB activities are READ
from Chapter 25's hand-over; photon data from the ENDF/B-VIII.0 overlay."""
import math
import common as c
import model as m
from scipy.optimize import minimize_scalar

r = c.Report()
tg = [("Lu-177 (Lu2O3, 60% Lu-176, 10 mg)", "Lu-177", "lu_direct.Lu-177.phi_th_trap.eob.A_GBq"),
      ("I-131 (Te target, 1 g)", "I-131", "i131_te.I-131.phi_th_trap.eob.A_GBq"),
      ("Cu-64 (Cu target, 100 mg)", "Cu-64", "cu_ng.Cu-64.phi_th_trap.eob.A_GBq"),
      ("Mo-99 (Mo target, 5 g)", "Mo-99", "mo_ng.Mo-99.phi_th_trap.eob.A_GBq")]
r.line("EOB activity of one trap capsule (Ch 25 keys), photon rate, kerma at 1 m")
rows = []
# [start: eob]
for lab, n, key in tg:
    A = c.ho(25, key) * 1e9                       # Bq
    ph = m.photons_per_Bq(c.lines(n))
    G = c.gamma_K(n)
    rows.append([n, A / 1e9, A * ph, A / 1e6 * G / 1e6])
# [end: eob]
r.table(["nuclide", "A_EOB GBq", "photons/s", "Gy/h at 1 m"], rows,
        ["", ".4g", ".3e", ".3e"])
r.line("point source, no shield, no container: a SOURCE yardstick, not a dose")
r.line()
r.line("decay of the same capsule after the end of irradiation (Gy/h at 1 m)")
tt = [0, 6, 24, 72, 168]
hdr = ["nuclide"] + [f"{t} h" for t in tt]
rows = []
for lab, n, key in tg:
    A = c.ho(25, key) * 1e9
    G = c.gamma_K(n)
    lam = c.lam(n)
    rows.append([n] + [A * math.exp(-lam * t * 3600) / 1e6 * G / 1e6 for t in tt])
r.table(hdr, rows, [""] + [".2e"] * len(tt))
r.line()
# Mo-99 + Tc-99m: transient equilibrium adds the daughter's photons
b = c.printed("companion/ch04/expected/lesson_twomember.txt", "b (total feeding of Tc-99m)")
lm, lt = c.lam("Mo-99"), c.lam("Tc-99m")
A0 = c.ho(25, "mo_ng.Mo-99.phi_th_trap.eob.A_GBq") * 1e9
G_mo, G_tc = c.gamma_K("Mo-99"), c.gamma_K("Tc-99m")
r.line("Mo-99 with its Tc-99m daughter (feeding fraction 0.8764, Ch 4)")
T_mo = c.ho(25, "mo_ng.Mo-99.phi_th_trap.basis.t_irr_d") * 86400.0
R0 = m.daughter_ratio(lm, lt, b, T_mo)
r.kv("irradiation time of the capsule (Ch 25)", T_mo / 86400, ".1f", "d")
r.kv("Tc-99m / Mo-99 activity, end of irradiation", R0, ".3f")
r.kv("Gamma_K Tc-99m", G_tc, ".4f")
# [start: moly]


def moly(t, R=R0):
    """Mo-99, Tc-99m: Gy/h at 1 m, t seconds after the end of irradiation;
    R = Tc/Mo activity ratio at that moment (R = 0: a washed column)."""
    Am, At = m.pair(A0, R * A0, lm, lt, b, t)
    return Am / 1e12 * G_mo, At / 1e12 * G_tc
# [end: moly]


for lab, R in (("capsule, the daughter made during irradiation is in it", R0), ("washed column, no daughter at time zero", 0.0)):
    r.line(lab)
    rows = [[t, *moly(t * 3600, R), sum(moly(t * 3600, R))] for t in (0, 1, 6, 24, 72, 168)]
    r.table(["t h", "Mo-99 Gy/h", "Tc-99m Gy/h", "total Gy/h"], rows, [".0f", ".3e", ".3e", ".3e"])
r.kv("capsule, sum over molybdenum alone, time zero", sum(moly(0.0)) / moly(0.0)[0], ".3f")
top = minimize_scalar(lambda h: -sum(moly(h * 3600, 0.0)), bounds=(1, 80), method="bounded")
r.kv("washed column, maximum after", top.x, ".2f", "h")
r.kv("  maximum / start", -top.fun / sum(moly(0.0, 0.0)), ".3f")
if __name__ == "__main__":
    r.save(c.out("l_f_targets"))
