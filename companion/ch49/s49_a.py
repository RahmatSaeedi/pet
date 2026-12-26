r"""Chapter 49: the puzzle of the two August days and the small sums of the new lessons
(rewrite of 2026-12-24).

  puzzle()    two INVENTED days, same tower; one cause at a time; random variation
  small()     one litre of air, one litre of sweat, the wet cloth, four slices by hand
  campus()    heat of the campus as built, from the Chapter 52 evening list
  stopped()   how fast the water warms when the tower stops (bound: no heat lost)
  fans()      one fan at full speed against two at half speed
  hybrid()    dry coil ahead of the wet section, against outdoor temperature
  published() Merkel numbers of a published calculation; measured exit air of a real
              tower (two constants fitted on half the runs, the rest predicted)
  fig_data()  CSV files for diagrams/ch49-*

Outputs expected/l_a_*.txt.  No limit, set point or adequacy statement."""
from __future__ import annotations

import json
import os

import numpy as np

import common as c
import model as m
import s49_d
import s49_e
import s49_g
from homayoun.report import Report, write_csv

A = c.AIR
D = c.r("puzzle_days")
HYB = c.r("hybrid")
P0_ATM = c.P_ATM


def out(name):
    return f"companion/ch49/expected/{name}.txt"


# ------------------------------------------------------------- the puzzle
def dry_density(T, rh, air=A):
    """kg of dry air in one cubic metre of moist air."""
    pv = rh * air.psat(T)
    return (air.P - pv) / (c.R_UNIV / c.M_AIR * (T + 273.15))


G_REF = c.M_SEC / c.FILL["LG_design"]
_w0 = c.w_for_wetbulb(c.TWB, c.TDB)
V_REF = G_REF / dry_density(c.TDB, A.rh_from_w(c.TDB, _w0))       # m3/s: a fan at fixed speed moves volume


def tower_cold(T, rh, fan=1.0, load=1.0, water=1.0, cf=1.0, nf=1.0, air=A, n=60):
    """Cold water of the fixed tower on a day (T, rh). fan, load, water, cf, nf multiply the base."""
    w = air.w_from_rh(T, rh)
    G = V_REF * fan * dry_density(T, rh, air)
    L = c.M_SEC * water
    LG = L / G
    R = c.RANGE * load / water
    h_in = air.h(T, w)
    twb = air.wetbulb(T, w)
    sup = m.fill_supply(s49_d.sizing()["c_fill"] * cf, LG, c.FILL["n_fill"] * nf)
    lo, hi = twb + 0.02, twb + 45.0
    f = lambda Tc: m.merkel_demand(Tc + R, Tc, h_in, LG, c.CW_SEC, air.h_sat, n=n) - sup
    if f(hi) > 0:
        return float("nan"), twb
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), twb


HOT, COOL = (D["T_hot_day_C"], D["RH_hot_day"]), (D["T_cool_day_C"], D["RH_cool_day"])


@c.memo
def puzzle(save=False):
    res = {}
    for name, (T, rh) in (("hot", HOT), ("cool", COOL)):
        tc, twb = tower_cold(T, rh)
        w = A.w_from_rh(T, rh)
        res[name] = {"T": T, "rh": rh, "wb": twb, "cold": tc, "w": w, "h": A.h(T, w) / 1e3,
                     "pv": rh * c.psat(T), "G": V_REF * dry_density(T, rh)}
    th = res["hot"]["cold"]
    w_h = res["hot"]["w"]
    cases = [("hot day (base)", th),
             ("cool day (all changes)", res["cool"]["cold"]),
             ("only temperature, same relative humidity", tower_cold(COOL[0], HOT[1])[0]),
             ("only temperature, same vapour content", tower_cold(COOL[0], A.rh_from_w(COOL[0], w_h))[0]),
             ("only relative humidity", tower_cold(HOT[0], COOL[1])[0]),
             ("only vapour content, at 38 C", tower_cold(HOT[0], A.rh_from_w(HOT[0], res["cool"]["w"]))[0]),
             ("only fan speed -10 %", tower_cold(*HOT, fan=0.9)[0]),
             ("only fan speed -25 %", tower_cold(*HOT, fan=0.75)[0]),
             ("only heat +10 %", tower_cold(*HOT, load=1.1)[0]),
             ("only heat +25 %", tower_cold(*HOT, load=1.25)[0])]
    res["cases"] = [(k, v, v - th) for k, v in cases]
    # how much slower a fan, or how much more heat, would imitate the cool day?
    target = res["cool"]["cold"]

    def solve(f, a, b):
        for _ in range(40):
            mid = 0.5 * (a + b)
            if f(mid) < target:
                a = mid
            else:
                b = mid
        return 0.5 * (a + b)
    res["load_equiv"] = solve(lambda x: tower_cold(*HOT, load=x)[0], 1.0, 4.0)
    res["fan_equiv"] = 1.0 / solve(lambda x: tower_cold(*HOT, fan=1.0 / x)[0], 1.0, 4.0)
    # relative humidity of the 31 C day at which both days give the same cold water
    lo, hi = 0.05, 0.95
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if tower_cold(COOL[0], mid)[0] < th else (lo, mid)
    res["rh_even"] = 0.5 * (lo + hi)
    # random variation
    rng = np.random.default_rng(int(D["seed"]))
    N = int(D["samples"])
    var = []
    for s in D["variation"]:
        u = lambda: 1.0 + s * rng.uniform(-1, 1)
        d1, d2, ok1, ok2, n1 = [], [], 0, 0, 0
        for _ in range(N):
            kw = dict(fan=u(), load=u(), water=u(), cf=u(), nf=u(), n=8)
            air = m.Air(c.psat, P0_ATM * (1 - 0.2 * s * rng.uniform(0, 1)), c.RV, c.M_AIR, c.M_W, c.CPA, A.cpv)
            a, b = tower_cold(*HOT, air=air, **kw)[0], tower_cold(*COOL, air=air, **kw)[0]
            if np.isfinite(a) and np.isfinite(b):
                n1 += 1
                ok1 += b > a
                d1.append(b - a)
            # tower of the base case, the two relative humidities vary independently
            a, b = tower_cold(HOT[0], HOT[1] * u(), n=8)[0], tower_cold(COOL[0], min(0.99, COOL[1] * u()), n=8)[0]
            ok2 += b > a
            d2.append(b - a)
        var.append((s, n1, ok1, min(d1), float(np.median(d1)), max(d1), ok2 / N, min(d2), max(d2)))
    res["var"] = var
    res["N"] = N
    if save:
        r = Report()
        r.line("Chapter 49 puzzle: two invented August days, one tower")
        r.kv("volume flow of the fan (fixed speed)", V_REF, ".1f", "m3/s")
        for k in ("hot", "cool"):
            d = res[k]
            r.line(f"{k:5s} T {d['T']:.0f} C RH {d['rh']*100:.0f} %  wet-bulb {d['wb']:.2f}  cold water {d['cold']:.2f}")
            r.line(f"      vapour {d['pv']:.0f} Pa  w {d['w']*1e3:.2f} g/kg  h {d['h']:.2f} kJ/kg  air {d['G']:.1f} kg/s")
        r.line()
        for k, v, dv in res["cases"]:
            r.line(f"{k:44s}{v:8.2f} C {dv:+7.2f} K")
        r.kv("heat that imitates the cool day", res["load_equiv"], ".3f", "x")
        r.kv("fan air that imitates the cool day", res["fan_equiv"], ".3f", "x")
        r.kv("RH of the 31 C day that would tie", res["rh_even"] * 100, ".1f", "%")
        r.line()
        r.line(f"random variation, uniform +-s, {N} draws, seed {D['seed']}")
        r.line("A: air, heat, water, fill c and n; the SAME tower on both days")
        r.line("B: the two relative humidities, independently")
        for s, n1, ok, a, md, b, o2, a2, b2 in var:
            r.line(f"s={s:.2f} A solved {n1} cool-warmer {ok} dT {a:.2f}/{md:.2f}/{b:.2f} K")
            r.line(f"       B cool-warmer {o2*100:.1f} %  dT {a2:.2f} ... {b2:.2f} K")
        r.save(out("l_a_puzzle"))
    return res


# ---------------------------------------------------------- the small sums
@c.memo
def small(save=False):
    res = {}
    T = 30.0
    ps = c.psat(T)
    rho_v = ps / (c.RV * (T + 273.15)) * 1e3          # g/m3 = mg/L
    res["ps30"], res["mgL30"] = ps, rho_v
    res["mgL20"] = c.psat(20.0) / (c.RV * 293.15) * 1e3
    lo, hi = 0.0, T
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if c.psat(mid) < 0.5 * ps else (lo, mid)
    res["dew"] = lo
    res["psT"] = [(t, c.psat(t), c.psat(t) / (c.RV * (t + 273.15)) * 1e3) for t in (0.01, 10, 20, 30, 40, 50)]
    # sweat: one litre in one hour; water at skin temperature
    h35 = A.latent(35.0)
    res["h35"], res["sweat_W"] = h35, h35 / 3600.0
    res["one_pct_K"] = 0.01 * A.latent(33.6) / c.CW_SEC / 0.99
    # enthalpy of one kg of dry air at 30 C, 50 %
    w = A.w_from_rh(30.0, 0.5)
    res["w3050"], res["h_parts"] = w, (A.cpa * 30 / 1e3, w * A.h0 / 1e3, w * A.cpv * 30 / 1e3)
    res["h3050"] = A.h(30.0, w) / 1e3
    res["wb3050"] = A.wetbulb(30.0, w)
    # the cloth: heat from the air against heat of evaporation, per unit h/c_p, Lewis = 1
    cloth = []
    for Ts in (30.0, 26.0, 22.0, 20.0, 18.0):
        ws = A.w_sat(Ts)
        cloth.append((Ts, A.cpa * (30.0 - Ts) / 1e3, (ws - w) * A.latent(Ts) / 1e3))
    res["cloth"] = cloth
    # four equal slices by hand, midpoints
    h_in = s49_d.design_air()[1]
    cw = c.CW_SEC
    rows = []
    for k in range(4):
        Tm = c.T_SEC_IN + (k + 0.5) * c.RANGE / 4
        ha, hs = h_in + cw * (Tm - c.T_SEC_IN), A.h_sat(Tm)
        rows.append((Tm, ha / 1e3, hs / 1e3, (hs - ha) / 1e3, cw * c.RANGE / 4 / (hs - ha)))
    res["slices"], res["sum4"] = rows, sum(x[4] for x in rows)
    res["exact"] = s49_d.sizing()["c_fill"]
    res["one"] = cw * c.RANGE / ((A.h_sat(c.T_SEC_IN + c.RANGE / 2) - h_in - cw * c.RANGE / 2))
    # the air a kilogram of water meets
    rho_da = dry_density(c.TDB, A.rh_from_w(c.TDB, _w0))
    res["m3_per_kg"] = 1 / rho_da
    # air if it only warmed up (no evaporation), 32 -> 37.2 C
    res["dry_air_needed"] = c.Q_DUTY / (A.cpa * (c.T_HOT_WATER - c.TDB))
    # one square metre of the bottom slice: 30 C water, 32 C air
    if save:
        r = Report()
        r.line("Chapter 49, small sums of the first lessons")
        r.table(["T C", "p_s Pa", "mg per litre"], [list(x) for x in res["psT"]], [".0f", ".0f", ".1f"])
        r.kv("dew point of air at 30 C, 50 %", res["dew"], ".2f", "degC")
        r.kv("latent heat at 35 C", h35 / 1e3, ".1f", "kJ/kg")
        r.kv("1 kg of sweat per hour", res["sweat_W"], ".0f", "W")
        r.kv("evaporate 1 %, rest cools by", res["one_pct_K"], ".2f", "K")
        r.kv("air 30 C, 50 %: w", w * 1e3, ".2f", "g/kg")
        r.kv("  cpa T, w h0, w cpv T", ", ".join(f"{x:.2f}" for x in res["h_parts"]), "", "kJ/kg")
        r.kv("  h, wet-bulb", f"{res['h3050']:.2f}, {res['wb3050']:.2f}")
        r.table(["cloth C", "gain kJ/kg", "loss kJ/kg"], [list(x) for x in cloth], [".0f", ".2f", ".2f"])
        r.line("four equal slices, midpoints")
        r.table(["T", "h air", "h sat", "diff", "c dT/diff"], [list(x) for x in rows], [".2f", ".2f", ".2f", ".2f", ".4f"])
        r.kv("sum of four", res["sum4"], ".4f")
        r.kv("one slice only", res["one"], ".4f")
        r.kv("Simpson 200", res["exact"], ".4f")
        r.kv("m3 of air per kg dry air, design", res["m3_per_kg"], ".3f")
        r.kv("dry air needed, 32 to 37.2 C", res["dry_air_needed"], ".0f", "kg/s")
        r.save(out("l_a_small"))
    return res


@c.memo
def campus(save=False):
    with open(os.path.join(c.ROOT, "companion", "ch52", "expected", "handover.json"), encoding="utf-8") as fh:
        P = float(json.load(fh)["evening.ten_loads.demand_kW"]["value"])
    e_per_J = s49_g.water()["E"] / c.Q_DUTY
    E = P * 1e3 * e_per_J
    res = {"P_kW": P, "E_kg_h": E * 3600, "share": P * 1e3 / c.Q_DUTY}
    if save:
        r = Report()
        r.kv("evening demand (Chapter 52)", P, ".1f", "kW")
        r.kv("over the 10 MW", res["share"] * 100, ".2f", "%")
        r.kv("evaporation if all went to a wet tower", res["E_kg_h"], ".0f", "kg/h")
        r.save(out("l_a_campus"))
    return res


def decay_1h_W():
    """Decay heat one hour after shutdown, read from the printed result of Chapter 22."""
    with open(os.path.join(c.ROOT, "companion", "ch22", "expected", "l_pool_a.txt"), encoding="utf-8") as fh:
        row = [x.split() for x in fh if x.startswith("1 h ")]
    assert len(row) == 1
    return float(row[0][2]) * 1e3


@c.memo
def stopped(save=False):
    rc = c.water(35.0, "rho") * c.water(35.0, "cp")
    V2 = c.WAT["system_volume_m3"]
    Vp = 200.0                                   # pool water, Chapter 48 (teaching)
    r1, r2 = c.Q_DUTY / (V2 * rc) * 60, c.Q_DUTY / ((V2 + Vp) * rc) * 60
    w = s49_g.water()
    loss = (w["E"] + w["D"]) / c.water(30.0, "rho") * 3600        # m3/h, blowdown shut
    res = {"K_min_loop": r1, "K_min_all": r2, "t10_all_min": 10 / r2, "loss_m3_h": loss,
           "t10pct_h": 0.1 * V2 / loss, "K_h_decay": decay_1h_W() / ((V2 + Vp) * rc) * 3600}
    if save:
        r = Report()
        for k, v in res.items():
            r.kv(k, v, ".3f")
        r.save(out("l_a_stopped"))
    return res


@c.memo
def fans(save=False):
    """Two equal cells.  All the water always runs; air and power follow the speed."""
    P1 = s49_e.fan()["P0"] / 1e3 / 2             # one cell of two, full speed
    res = {"cell": P1, "two_full": 2 * P1, "one_full": P1, "two_half": 2 * P1 / 8}
    res["speed80"] = 0.8 ** 3
    # speed needed to hold 30 C on cooler days
    rows = []
    for twb in (22.0, 18.0, 14.0, 10.0):
        T = twb + 10
        rh = A.rh_from_w(T, c.w_for_wetbulb(twb, T))
        lo, hi = 0.2, 1.2
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            tc = tower_cold(T, rh, fan=mid)[0]
            if not tc <= c.T_SEC_IN:
                lo = mid
            else:
                hi = mid
        rows.append((twb, hi, hi ** 3, hi ** 3 * 2 * P1 * dry_density(T, rh) / dry_density(c.TDB, A.rh_from_w(c.TDB, _w0))))
    res["rows"] = rows
    if save:
        r = Report()
        r.kv("two cells full / one full / two at half", f"{2*P1:.1f} / {P1:.1f} / {2*P1/8:.1f}", "", "kW")
        r.table(["Twb", "speed", "speed^3", "kW"], [list(x) for x in rows], [".0f", ".3f", ".3f", ".1f"])
        r.save(out("l_a_fans"))
    return res


@c.memo
def hybrid(save=False):
    UA, k = HYB["UA_dry_MW_K"] * 1e6, HYB["air_ratio"]
    Cw, Ca = c.M_SEC * c.CW_SEC, k * G_REF * (c.CPA + _w0 * A.cpv)
    Cmin, Cr = min(Cw, Ca), min(Cw, Ca) / max(Cw, Ca)
    eps = c.m48.eff_counter(UA / Cmin, Cr)
    rows = []
    for T in HYB["Tdb_list_C"]:
        q = max(0.0, eps * Cmin * (c.T_HOT_WATER - T))
        rows.append((T, q / 1e6, q / c.Q_DUTY, 1 - q / c.Q_DUTY))
    res = {"eps": eps, "NTU": UA / Cmin, "Cr": Cr, "Cmin": Cmin, "rows": rows}
    if save:
        r = Report()
        r.kv("NTU, Cr, eps", f"{UA/Cmin:.3f}, {Cr:.4f}, {eps:.4f}")
        r.table(["Tdb", "dry MW", "dry share", "left for evaporation"], [list(x) for x in rows], [".0f", ".2f", ".3f", ".3f"])
        r.save(out("l_a_hybrid"))
    return res


# ------------------------------------------------- comparison with others
COBEM = [(35, .003474, 4.0, 4.908, .6157, .6154), (17, .001192, 4.0, 5.259, .4484, .4483), (7, .0006157, 4.0, 11.25, .372, .372)]
# SRNL-STI-2009-00137, Table 5, counterflow tower, four fans on: T C, RH, hot water C, water kg/s, exit air C
SRNL = [(24.40, .86, 28.02, 329.4, (25.67, 25.56, 25.23)), (25.17, .80, 27.84, 329.41, (25.69, 25.56, 25.17, 25.17)),
        (28.22, .68, 28.92, 337.2, (27.21, 26.73, 26.73, 26.73)), (27.44, .77, 28.05, 319.42, (26.34, 26.34, 26.02, 26.03)),
        (24.01, .94, 26.15, 316.1, (24.40, 24.27, 24.08, 24.40)), (24.40, .94, 27.56, 449.2, (25.95, 25.56, 25.46, 25.66)),
        (21.33, .81, 22.72, 416.8, (21.71, 21.33, 21.14, 21.33)), (21.33, .98, 23.80, 426.7, (22.09,)),
        (27.12, .70, 27.25, 646.33, (26.34, 25.76, 25.56, 25.95)), (19.60, .97, 22.95, 562.6, (21.12, 21.16, 20.81, 21.02)),
        (28.60, .69, 25.46, 635.1, (25.13, 24.69, 24.98, 25.13))]


def _exit(row, G, cc):
    T, rh, Th, L, _ = row
    w = A.w_from_rh(T, rh)
    h, LG = A.h(T, w), L / G
    N = cc * LG ** (1 - c.FILL["n_fill"])
    a, b = A.wetbulb(T, w) - 1, Th
    q = None
    for _ in range(30):
        x = 0.5 * (a + b)
        try:
            t = m.poppe(A, x, L, G, N, h, w, 4180.0, 1.0, True, steps=20)
        except (ValueError, OverflowError, ZeroDivisionError):
            b = x
            continue
        if not np.isfinite(t["Tw_top"]) or t["Tw_top"] > Th:
            b = x                       # too hot, or run away towards boiling (w_sat then raises)
        else:
            a, q = x, t
    return q["T_air_out"], A.rh_from_w(q["T_air_out"], q["w_out"])


@c.memo
def published(save=False):
    res = {"cobem": []}
    for T, w, L, G, ref, refi in COBEM:
        h = A.h(T, w)
        res["cobem"].append((T, m.merkel_demand(40, 30, h, L / G, 4180.0, A.h_sat, n=200), refi))
    obs = np.array([np.mean(r[4]) for r in SRNL])
    wb = np.array([A.wetbulb(r[0], A.w_from_rh(r[0], r[1])) for r in SRNL])
    fit, tst = np.arange(0, len(SRNL), 2), np.arange(1, len(SRNL), 2)
    best = None
    for G in range(300, 1501, 100):
        for cc in (0.6, 1.0, 1.5, 1.8, 2.2, 2.6, 3.0, 3.5):
            p = np.array([_exit(SRNL[i], float(G), cc)[0] for i in fit])
            e = float(np.sqrt(np.mean((p - obs[fit]) ** 2)))
            if best is None or e < best[0]:
                best = (e, G, cc)
    full = [_exit(r, float(best[1]), best[2]) for r in SRNL]
    pr = np.array([x[0] for x in full])
    base = wb + np.mean(obs[fit] - wb[fit])
    rms = lambda d: float(np.sqrt(np.mean(d ** 2)))
    res.update(best=best, rms_fit=rms(pr[fit] - obs[fit]), rms_test=rms(pr[tst] - obs[tst]), max_test=float(max(abs(pr[tst] - obs[tst]))),
               rms_wb=rms(base[tst] - obs[tst]), rms_const=rms(np.mean(obs[fit]) - obs[tst]), n_test=len(tst), n_fit=len(fit), rh=[x[1] for x in full],
               pred=pr.tolist(), obs=obs.tolist(), tst=tst.tolist(), fit=fit.tolist())
    # WMO psychrometer coefficient (Assmann, Annex 4.B) at 22 C against the balance on the cloth
    A_wmo = 6.53e-4 * (1 + 0.000944 * 22.0)
    w3050 = A.w_from_rh(30.0, 0.5)
    res["A_wmo"] = A_wmo
    res["wb_wmo"], res["wb_own"] = A.wetbulb_gamma(30.0, w3050, A_wmo), A.wetbulb(30.0, w3050)
    if save:
        r = Report()
        r.line("published calculation (2013): water 40 to 30 C, KaV/L")
        for T, a, b in res["cobem"]:
            r.line(f"  air {T:2.0f} C: ours {a:.4f}  paper {b:.4f}  {100*(a/b-1):+.2f} %")
        r.line("measured exit air of a counterflow tower (2009), 11 runs")
        r.kv("fitted on runs 1,3,5..: air kg/s, c", f"{best[1]}, {best[2]}")
        r.kv("rms on fitted runs", res["rms_fit"], ".2f", "K")
        r.kv("rms on the other runs", res["rms_test"], ".2f", "K")
        r.kv("largest miss on the other runs", res["max_test"], ".2f", "K")
        r.kv("rms: wet-bulb plus a constant", res["rms_wb"], ".2f", "K")
        r.kv("rms: one constant temperature", res["rms_const"], ".2f", "K")
        r.kv("wet-bulb 30 C/50 %: cloth, WMO formula", f"{res['wb_own']:.2f}, {res['wb_wmo']:.2f}")
        r.save(out("l_a_published"))
    return res


def fig_data():
    # psychrometric chart: humidity ratio (g/kg) against dry-bulb for RH lines, and two wet-bulb lines
    rows = []
    for T in np.arange(0, 45.1, 1.0):
        rows.append([T] + [1e3 * A.w_from_rh(max(T, 0.01), q) for q in (1.0, 0.8, 0.6, 0.4, 0.2)])
    write_csv("diagrams/data/ch49-psychro.csv", ["T", "r100", "r80", "r60", "r40", "r20"], rows)
    rows = [[T, c.psat(max(T, 0.01)) / 1e3] for T in np.arange(0, 50.1, 1.0)]
    write_csv("diagrams/data/ch49-psat.csv", ["T", "ps"], rows)
    h_in = s49_d.design_air()[1]
    rows = [[T, A.h_sat(T) / 1e3, (h_in + c.CW_SEC * (T - 30)) / 1e3] for T in np.linspace(20, 40, 41)]
    write_csv("diagrams/data/ch49-merkel.csv", ["T", "hs", "h"], rows)
    rows = []
    for i in range(41):
        T = 15 + i * 0.4
        w = A.w_from_rh(30.0, 0.5)
        rows.append([T, A.cpa * (30 - T) / 1e3, (A.w_sat(T) - w) * A.latent(T) / 1e3])
    write_csv("diagrams/data/ch49-cloth.csv", ["T", "gain", "loss"], rows)
    rows = []
    for q in np.arange(0.05, 0.951, 0.05):
        rows.append([100 * q, tower_cold(31.0, q)[0], tower_cold(38.0, q)[0] if q < 0.9 else float("nan")])
    write_csv("diagrams/data/ch49-answer.csv", ["rh", "t31", "t38"], rows)


if __name__ == "__main__":
    for f in (puzzle, small, campus, stopped, fans, hybrid, published):
        f(True)
    fig_data()
    print("l_a: ok")
