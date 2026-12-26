r"""The puzzle of Chapter 59: the run of every day becomes twice as long.  What does each store hold at the end?

A store that is filled at a constant rate R and emptied at k per second holds N(T) = R/k (1 - exp(-kT)).  Twice the run
gives 1 + exp(-kT) times as much: the strength of the source is not in this ratio.  The wall is no store; the dose behind
it doubles and lam_eff ln 2 of concrete brings it back.  Each cause is then changed alone, and all inputs together."""
import math

import numpy as np

import common as c
import model as m

r = c.Report()
V = {}
T1 = float(c.BEAM["hours_per_day"]) * 3600.0
lamAr, lamF = c.lam_half("Ar-41"), c.lam_half("F-18")
lamCo, lamN = c.lam_half("Co-60"), c.lam_half("N-16")
lamEu = m.decay_const(c.EU["half_life_a"] * c.YR_S)
lv = c.EXH["ach_base_per_h"] / 3600.0
H1 = float(c.ACT["hours_per_year"])

# ---- the four answers, 2 h and 4 h
w1, w2 = c.wall_cm(hours=H1), c.wall_cm(hours=2 * H1)
P = c.ho(32, "ar41.production_rate.vault_air")
k = lamAr + lv
ar = [lamAr * m.air_build_atoms(P, lamAr, lv, t) / c.V_AIR for t in (T1, 2 * T1)]
sat = c.ho(29, "liquid.F18.saturation_per_uA") * c.I_TOT                      # GBq, both targets
f18 = [sat * (-math.expm1(-lamF * t)) for t in (T1, 2 * T1)]
phi = c.ho(32, "vault.thermal_flux.room_balance")
nCo = m.atoms_per_g(c.TRC["co_ordinary"], c.AW["Co"])
sCo = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"]
nEu = m.atoms_per_g(c.TRC["eu_ordinary"], c.EU["atomic_weight"], c.EU["abundance_Eu151"])
TY = c.ACT["years"] * c.YR_S


def conc(n, s, lam, hours, years):
    return m.activity_after(n, s, phi, lam, years * c.YR_S, hours * 3600.0 / c.YR_S)


co = [conc(nCo, sCo, lamCo, h, 20) for h in (H1, 2 * H1)]
eu = [conc(nEu, c.EU["sigma_b"], lamEu, h, 20) for h in (H1, 2 * H1)]
r.table(["quantity", "2 h a day", "4 h a day", "ratio"],
        [["wall cm", w1, w2, w2 / w1], ["Ar-41 Bq/m3 at the end", ar[0], ar[1], ar[1] / ar[0]],
         ["F-18 GBq at the end", f18[0], f18[1], f18[1] / f18[0]], ["Co-60 Bq/g after 20 a", co[0], co[1], co[1] / co[0]],
         ["Eu-152 Bq/g after 20 a", eu[0], eu[1], eu[1] / eu[0]]], ["s", ".5g", ".5g", ".4f"])
r.kv("wall change", w2 - w1, ".2f", "cm")
r.kv("half-lives Ar-41, F-18", f"{math.log(2) / lamAr / 3600:.4f}, {math.log(2) / lamF / 3600:.4f}", "", "h")
V.update({"wall1": w1, "wall2": w2, "ar1": ar[0], "ar2": ar[1], "f1": f18[0], "f2": f18[1], "co1": co[0], "co2": co[1],
          "eu1": eu[0], "eu2": eu[1]})
r.line()
r.line("x = kT and the ratio 1 + exp(-x), T = 2 h")
for nm, kk in (("N-16 in water, decay only", lamN), ("Ar-41, fan on", k), ("Ar-41, no fan", lamAr), ("F-18 in the target", lamF),
               ("Eu-152", lamEu), ("Co-60", lamCo)):
    x = kk * T1
    r.kv(nm, f"{x:.4g}   {m.doubling(x):.5f}", "", "")
    V["x." + nm] = x
    V["ratio." + nm] = m.doubling(x)

# ---- each cause alone
r.line()
r.line("one thing changed at a time: argon ratio, fluorine ratio, wall change")
rows = []


def case(name, ach=3.0, T=2.0, Q=1.0, lam=None, split=False):
    ka = lamAr + ach / 3600.0
    xa, xf = ka * T * 3600.0, lamF * T * 3600.0
    ra, rf = m.doubling(xa), m.doubling(xf)
    ww = c.wall_cm(Q=Q * c.Q_WALL, lam=lam, hours=2 * H1) - c.wall_cm(Q=Q * c.Q_WALL, lam=lam, hours=H1)
    rows.append([name, ra, rf, ww])
    V["cause." + name] = [ra, rf, ww]


case("base")
case("fan off", ach=0.0)
case("fan at 0.5 per hour", ach=0.5)
case("fan at 1 per hour", ach=1.0)
case("source x 4", Q=4.0)
case("source / 4", Q=0.25)
case("one-hour run", T=1.0)
case("lambda 11.4 cm", lam=11.4)
case("lambda 16.8 cm", lam=16.8)
r.table(["case", "Ar ratio", "F ratio", "wall +cm"], rows, ["s", ".4f", ".4f", ".2f"])


def daily_ratio(lam_, days=5000):
    """Doubled run of every day, for a nuclide of decay constant lam_, at the last minute of beam of the last day."""
    q = math.exp(-lam_ * 86400.0)
    a = [-math.expm1(-lam_ * h * 3600.0) * (1 - q ** days) / (1 - q) for h in (2.0, 4.0)]
    return a[1] / a[0]


V["co.half"] = {n: daily_ratio(math.log(2) / s) for n, s in (("5.27 a", math.log(2) / lamCo), ("1 a", c.YR_S), ("1 d", 86400.0), ("Ar-41", math.log(2) / lamAr))}
r.kv("cobalt ratio if its half-life were", ", ".join(f"{k_} {x_:.4f}" for k_, x_ in V["co.half"].items()), "", "")

# ---- a day of two separate runs: 2 h, a pause of 2 h, 2 h; the argon at the end of the second
for ach in (3.0, 0.0):
    ka = lamAr + ach / 3600.0
    V[f"split.{ach:g}"] = 1.0 + math.exp(-ka * 2 * T1)
    r.kv(f"two runs of 2 h with 2 h between, ACH {ach:g}: ratio at the last minute", V[f"split.{ach:g}"], ".5f")
# ---- what leaves the building in a day (all atoms not decayed in the room)
made = [P * t for t in (T1, 2 * T1)]
V["ar.made1"], V["ar.made2"] = made
V["ar.out_share"] = lv / k
r.kv("Ar-41 atoms leaving with the air per day, 2 h / 4 h", f"{made[0] * lv / k:.4g} / {made[1] * lv / k:.4g}", "", "")
# ---- the years doubled instead of the hours
co40, eu40 = conc(nCo, sCo, lamCo, H1, 40), conc(nEu, c.EU["sigma_b"], lamEu, H1, 40)
V["co40"], V["eu40"] = co40, eu40
r.kv("20 -> 40 years, Co-60 ratio", co40 / co[0], ".4f")
r.kv("20 -> 40 years, Eu-152 ratio", eu40 / eu[0], ".4f")

# ---- everything together, at random
r.line()
rng = np.random.default_rng(590)
N = 2000
r.line(f"{N} cases, lambda, source, goal, distance, h*, run length, fan and hours changed together and at random")
for w in (10, 25, 50):
    f = 1.0 + w / 100.0 * (2.0 * rng.random((N, 7)) - 1.0)
    ra = 1.0 + np.exp(-(lamAr + lv * f[:, 0]) * T1 * f[:, 1])
    rf = 1.0 + np.exp(-lamF * T1 * f[:, 1])
    dw = np.empty(N)
    rel = np.empty(N)
    for i in range(N):
        kw = dict(Q=c.Q_WALL * f[i, 2], h=c.SRC34["h_pSv_cm2"] * f[i, 5], r_in=c.SRC34["r_in_m"] * f[i, 3],
                  lam=c.SRC34["lambda_cm"] * f[i, 4], goal=c.GOAL_A * f[i, 6])
        a, b = c.wall_cm(hours=H1, **kw), c.wall_cm(hours=2 * H1, **kw)
        dw[i], rel[i] = b - a, b / a - 1.0
    V[f"rand{w}"] = dict(order=int(np.sum((ra < rf) & (rf < 2.0))), ar_max=float(ra.max()), ar_small=int(np.sum(ra < 1.05)),
                         f_min=float(rf.min()), f_max=float(rf.max()), w_min=float(dw.min()), w_max=float(dw.max()),
                         rel_max=float(rel.max()), less=int(np.sum(ra - 1.0 < rel)), n=N)
    r.kv(f"up to {w} %", str(V[f"rand{w}"]), "", "")
r.save(c.out("l_puzzle"))
c.save_values("puzzle", V)
