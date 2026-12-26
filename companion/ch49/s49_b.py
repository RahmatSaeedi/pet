r"""Chapter 49, programs of the second round (2026-12-24): the numbers the three reviewers asked for.

  sat_table()   saturation pressure, humidity ratio, enthalpy, 18 to 40 C (printed, generated)
  two_tank()    the tower stops: secondary water and pool as two tanks joined by the exchanger
  days()        the two puzzle days and a cold day in the marching model, duty held
  from_cool()   one cause at a time starting from the cool day; water flow and fill as causes
  separate()    random test in which the tower differs between the two days
  rules()       measured exit air: the fitted model against one-constant rules, halves exchanged
  poppe_paper() Poppe numbers of the 2013 paper, its own equations and inputs, three airs
  extras()      the short numbers of boxes and supplementary lessons

Outputs expected/l_b_*.txt.  No limit, set point or adequacy statement."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
import s49_a
import s49_d
import s49_e
import s49_f
import s49_g
import s49_h
from homayoun.report import Report

A = c.AIR
HOT, COOL = s49_a.HOT, s49_a.COOL


def out(name):
    return f"companion/ch49/expected/{name}.txt"


def _kv(name, title, res):
    r = Report()
    r.line(title)
    for k, v in res.items():
        r.kv(k, v if isinstance(v, (int, float)) else str(v), ".5g" if isinstance(v, (int, float)) else "")
    r.save(out(name))


def bis(f, a, b, n=60):
    """Root of an increasing f."""
    for _ in range(n):
        x = 0.5 * (a + b)
        a, b = (x, b) if f(x) < 0 else (a, x)
    return 0.5 * (a + b)


@c.memo
def sat_table(save=False):
    rows = [(T, c.psat(T), A.w_sat(T) * 1e3, A.h_sat(T) / 1e3) for T in (18, 20, 21, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40)]
    if save:
        r = Report()
        r.table(["T C", "p_s Pa", "w_s g/kg", "h_s kJ/kg"], [list(x) for x in rows], [".0f", ".0f", ".1f", ".1f"])
        r.save(out("l_b_sat"))
    return rows


@c.memo
def two_tank(save=False):
    """Heat enters the pool; the exchanger carries it to the secondary water, which has no way out.
    At t = 0 the exchanger still delivers the full duty (steady state of the moment before)."""
    rc = c.water(35.0, "rho") * c.water(35.0, "cp")
    C2, Cp = c.WAT["system_volume_m3"] * rc, 200.0 * rc
    # exchanger: q = K (T_pool - T_secondary) with K from the steady state of the design
    K = c.Q_DUTY / (c.T_HOT_IN + c.ch48("balance.loop_temperature_rise") - c.T_SEC_IN)
    Tp = c.T_HOT_IN + c.ch48("balance.loop_temperature_rise")
    Ts, t, dt, rec = c.T_SEC_IN, 0.0, 0.5, {}
    Tp0, Ts0 = Tp, Ts
    while t < 1300:
        q = K * (Tp - Ts)
        Tp += (c.Q_DUTY - q) / Cp * dt
        Ts += q / C2 * dt
        t += dt
        if abs(t - 60) < 1e-6:
            rec["sec_first_minute_K"] = Ts - Ts0
        if Ts - Ts0 >= 10 and "t_sec_10K_min" not in rec:
            rec["t_sec_10K_min"], rec["pool_then_K"] = t / 60, Tp - Tp0
        if abs(t - s49_a.stopped()["t10_all_min"] * 60) < dt / 2:
            rec["at_mean10_sec_K"], rec["at_mean10_pool_K"] = Ts - Ts0, Tp - Tp0
    rec["check_mean_K"] = (rec["at_mean10_sec_K"] * C2 + rec["at_mean10_pool_K"] * Cp) / (C2 + Cp)
    if save:
        _kv("l_b_twotank", "two tanks, tower stopped, 10 MW continues", rec)
    return rec


@c.memo
def days(save=False):
    res = {}
    for k, (T, rh) in {"sat": HOT, "tue": COOL, "cold": (5.0, 0.70)}.items():
        G = s49_a.V_REF * s49_a.dry_density(T, rh)
        d = s49_d.run_duty(T, A.w_from_rh(T, rh), G)
        for x in ("Tc", "E", "T_out", "rh_out"):
            res[f"{k}_{x}"] = d[x]
    res["E_latent"] = s49_g.water()["E_latent"]
    res["epa_pct"] = c.RANGE / (10 / 1.8)
    res["model_pct"] = s49_g.water()["E_over_L"] * 100
    d = s49_d.run_duty(35.0, A.w_from_rh(35.0, 0.25))
    res["ex14_E"], res["ex14_m3h_per_MW"] = d["E"], d["E"] * 3600 / c.water(30.0, "rho") / (c.Q_DUTY / 1e6)
    if save:
        _kv("l_b_days", "marching model, duty held", res)
    return res


@c.memo
def from_cool(save=False):
    tc = s49_a.tower_cold
    base, hot = tc(*COOL)[0], tc(*HOT)[0]
    w_c, w_h = A.w_from_rh(*COOL), A.w_from_rh(*HOT)
    # the same step in temperature, 38 to 31 C, with the cool day's air
    res = {"same_rh_38to31": base - tc(HOT[0], COOL[1])[0],
           "same_vapour_38to31": base - tc(HOT[0], A.rh_from_w(HOT[0], w_c))[0],
           "same_rh_from_hot": tc(COOL[0], HOT[1])[0] - hot,
           "same_vapour_from_hot": tc(COOL[0], A.rh_from_w(COOL[0], w_h))[0] - hot}
    for x in (0.5, 0.6, 0.8, 1.2, 1.5, 2.0, 2.5):
        res[f"water_x{x}"] = tc(*HOT, water=x)[0] - hot
    res["fill_equiv"] = bis(lambda f: base - tc(*HOT, cf=f)[0], 0.2, 1.0)
    # equal mass of dry air instead of equal volume
    def mass(T, rh):
        h = A.h(T, A.w_from_rh(T, rh))
        return m.cold_water(c.RANGE, h, 1.0, c.CW_SEC, A.h_sat, s49_d.sizing()["c_fill"], 15.0, 60.0)
    res["mass_hot"], res["mass_cool"] = mass(*HOT), mass(*COOL)
    res["G_hot"], res["G_cool"] = (s49_a.V_REF * s49_a.dry_density(*d) / s49_a.G_REF for d in (HOT, COOL))
    if save:
        _kv("l_b_fromcool", "causes, second starting point", res)
    return res


@c.memo
def separate(save=False):
    """Fan, heat, water and the two fill constants drawn SEPARATELY for each day."""
    rng = np.random.default_rng(int(s49_a.D["seed"]) + 1)
    N, res = int(s49_a.D["samples"]), {}
    for s in s49_a.D["variation"]:
        u = lambda: 1.0 + s * rng.uniform(-1, 1)
        kw = lambda: dict(fan=u(), load=u(), water=u(), cf=u(), nf=u(), n=8)
        ok = n = 0
        for _ in range(N):
            a, b = s49_a.tower_cold(*HOT, **kw())[0], s49_a.tower_cold(*COOL, **kw())[0]
            if np.isfinite(a) and np.isfinite(b):
                n += 1
                ok += b > a
        res[f"s{int(s*100)}"] = 100.0 * ok / n
        res[f"n{int(s*100)}"] = n
    if save:
        _kv("l_b_separate", "tower drawn separately per day: % of draws, cool day warmer", res)
    return res


@c.memo
def rules(save=False):
    S = s49_a.SRNL
    obs = np.array([np.mean(r[4]) for r in S])
    wb = np.array([A.wetbulb(r[0], A.w_from_rh(r[0], r[1])) for r in S])
    th = np.array([r[2] for r in S])
    odd, even = np.arange(0, len(S), 2), np.arange(1, len(S), 2)
    rms = lambda d: float(np.sqrt(np.mean(np.asarray(d) ** 2)))
    grid, Gs, Cs = {}, range(400, 1301, 100), (0.6, 0.73, 1.0, 1.3, 1.6, 1.9, 2.2, 2.6, 3.0, 3.4)
    for G in Gs:
        for cc in Cs:
            grid[(G, cc)] = np.array([s49_a._exit(r, float(G), cc)[0] for r in S])
    res = {}
    for name, f, t in (("A", odd, even), ("B", even, odd)):
        best = min(grid, key=lambda k: rms(grid[k][f] - obs[f]))
        e0 = rms(grid[best][f] - obs[f])
        near = sorted({k[1] for k in grid if rms(grid[k][f] - obs[f]) < 1.1 * e0})
        k = float(np.sum((th - wb)[f] * (th - obs)[f]) / np.sum((th - wb)[f] ** 2))
        mean = 0.5 * (th + wb)
        res.update({f"{name}_best_G": best[0], f"{name}_best_c": best[1], f"{name}_fit": e0,
                    f"{name}_test": rms(grid[best][t] - obs[t]),
                    f"{name}_c_within_10pct": near,
                    f"{name}_rule_mean": rms(mean[t] + np.mean((obs - mean)[f]) - obs[t]),
                    f"{name}_rule_share": rms(th[t] - k * (th - wb)[t] - obs[t]),
                    f"{name}_rule_hot": rms(th[t] + np.mean((obs - th)[f]) - obs[t]),
                    f"{name}_rule_wetbulb": rms(wb[t] + np.mean((obs - wb)[f]) - obs[t])})
        own = min((G for G in Gs), key=lambda G: rms(grid[(G, 0.73)][f] - obs[f]))
        res[f"{name}_own_c_test"] = rms(grid[(own, 0.73)][t] - obs[t])
    res["worst_grid_miss"] = max(float(np.max(np.abs(v - obs))) for v in grid.values())
    res["between"] = int(np.sum((obs > wb) & (obs < th)))
    if save:
        _kv("l_b_rules", "measured exit air: fitted model and simple rules (rms K)", res)
    return res


def _bosnjakovic(ws, w):
    x = (ws + 0.622) / (w + 0.622)
    return 0.866 ** (2 / 3) * ((x - 1) / math.log(x) if abs(x - 1) > 1e-9 else 1.0)


PAPER_POPPE = {35: 0.7114, 17: 0.5091, 7: 0.4181}


@c.memo
def poppe_paper(save=False):
    res = {}
    for T, w, L, G, _, _ in s49_a.COBEM:
        def number(Lef=1.0, P=None):
            air = A if P is None else m.Air(c.psat, P, c.RV, c.M_AIR, c.M_W, c.CPA, A.cpv)
            h, Lb = air.h(T, w), L
            for _ in range(12):
                def f(N):
                    try:
                        q = m.poppe(air, 30.0, Lb, G, N, h, w, 4180.0, Lef, steps=200)
                    except (ValueError, OverflowError):
                        return 1.0
                    return q["Tw_top"] - 40.0 if np.isfinite(q["Tw_top"]) else 1.0
                N = bis(f, 0.05, 1.2 * L / G, 50)
                q = m.poppe(air, 30.0, Lb, G, N, h, w, 4180.0, Lef, steps=200)
                Lb = L - G * (q["w_out"] - w)
            return N * G / L, q, N * G / Lb
        a, q, a2 = number(_bosnjakovic)
        res[f"{T}_own"] = a
        res[f"{T}_own_cold_flow"] = a2
        res[f"{T}_own_Lewis1"] = number(1.0)[0]
        res[f"{T}_own_90kPa"] = number(_bosnjakovic, 90e3)[0]
        res[f"{T}_paper"] = PAPER_POPPE[T]
        res[f"{T}_exit_T"], res[f"{T}_exit_w"] = q["T_air_out"], q["w_out"]
        res[f"{T}_exit_rh"] = A.rh_from_w(q["T_air_out"], q["w_out"])
    if save:
        _kv("l_b_poppe", "Poppe numbers of the 2013 paper: printed against ours", res)
    return res


@c.memo
def extras(save=False):
    R, r = {}, c.water(30.0, "rho")
    h_in = s49_d.design_air()[1]
    w_d = s49_d.design_air()[0]
    # K1, K2 wet-bulb
    for q in (0.35, 0.40, 0.45):
        R[f"wb30_{int(q*100)}"] = A.wetbulb(30.0, A.w_from_rh(30.0, q))
    A90 = m.Air(c.psat, 90e3, c.RV, c.M_AIR, c.M_W, c.CPA, A.cpv)
    rh = A.rh_from_w(c.TDB, w_d)
    R["wb_90kPa"] = A90.wetbulb(c.TDB, A90.w_from_rh(c.TDB, rh))
    R["Tsat_of_h_in"] = bis(lambda T: A.h_sat(T) - h_in, 0, 40)
    R["cloth_coeff_22"] = A.cpa / (A.eps * A.latent(22.0))
    R["wmo_coeff_22"] = 6.53e-4 * (1 + 0.000944 * 22.0)
    # K3
    w3 = c.w_for_wetbulb(24.0, 32.0); h3 = A.h(32.0, w3); cw = c.water(32.0, "cp")
    d3 = [A.h_sat(29 + f * 6) - (h3 + 1.2 * cw * f * 6) for f in m.STATIONS4]
    R["we3_mean_dh_error_pct"] = 100 * ((1 / np.mean(d3)) / np.mean([1 / x for x in d3]) - 1)
    # M8 of the reader: three trials at L/G = 1.2
    sup12 = m.fill_supply(s49_d.sizing()["c_fill"], 1.2, c.FILL["n_fill"])
    R["supply12"] = sup12
    for T in (30, 31, 32):
        R[f"need12_{T}"] = m.merkel_demand(T + c.RANGE, T, h_in, 1.2, c.CW_SEC, A.h_sat, n=200)
    R["slope12"] = 1.2 * c.CW_SEC / 1e3
    # K4 water flow with fixed air, heat, cold water
    f0 = [x for x in s49_d.sizing()["flows"]]
    ref = [x[3] for x in f0 if abs(x[0] - c.Q_SEC_M3H) < 1][0]
    for x in f0:
        R[f"flow{x[0]:.0f}_range"], R[f"flow{x[0]:.0f}_KaV"] = x[1], x[3] / ref
    # K5 fill needed to hold 30 C
    d0 = s49_d.sizing()["c_fill"]
    for row in s49_e.climate()["rows"]:
        if row[0] >= 24:
            R[f"hold30_{row[0]:.1f}"] = row[4] / d0
    # K6
    b = s49_d.base()
    R["dropped_MW"] = b["E"] * c.CW_SEC * c.T_SEC_IN / 1e6
    # K7
    def tc(tw):
        T = tw + c.TDB - c.TWB
        return m.cold_water(c.RANGE, A.h(T, c.w_for_wetbulb(tw, T)), 1.0, c.CW_SEC, A.h_sat, d0, tw + 0.02, tw + 60)
    for f in (1.1, 1.2):
        R[f"wb_UA{f}"] = bis(lambda tw: s49_e.ua_ratio(tc(tw)) - f, 20, 28)
    # K8
    v = s49_e.fan()["V0"] / (math.pi * 25)
    R["mouth_speed"], R["mouth_dyn_Pa"] = v, 0.5 * s49_e.fan()["rho_in"] * v * v
    # K10, K11, K12
    for k in (3, 5, 8, 1e6):
        R[f"dry20_k{k:g}"] = s49_f.dry_rating(20.0, k)["UAcp"]
    wet20 = [x for x in s49_f.compare()["rows"] if x[0] == 20][0][2]
    R["dry_inf_over_wet"] = R["dry20_k1e+06"] / wet20
    d25, d20 = s49_f.dry_rating(25.0, 3), s49_f.dry_rating(20.0, 3)
    R["dry25_eps"], R["dry25_UA"], R["dry25_ratio"] = d25["eps"], d25["UAcp"], d25["UAcp"] / d20["UAcp"]
    R["par_limit"], R["eps20"] = 1 / (1 + d20["Cr"]), d20["eps"]
    R["par_NTU_over"] = -math.log(1 - d20["eps"] * (1 + d20["Cr"])) / (1 + d20["Cr"]) / d20["NTU"]
    R["dry28_cold"] = [x[1] for x in s49_f.dry()["rows"] if x[0] == 28][0]
    # K13..K15 water
    w = s49_g.water(); E, D = w["E"], w["D"]
    mk = lambda C: m.cycles_balance(E, D, C)
    b4 = mk(4.0)
    R["pct_E"], R["pct_B"], R["pct_D"] = (100 * x / b4["M"] for x in (E, b4["B"], D))
    R["M8_vs_M4_pct"], R["M2_vs_M4_pct"] = (100 * (mk(C)["M"] / b4["M"] - 1) for C in (8.0, 2.0))
    V = c.WAT["system_volume_m3"] * r
    for C in (3.0, 4.0, 6.0):
        R[f"tau_h_C{C:.0f}"] = V / (mk(C)["B"] + D) / 3600
    t4 = R["tau_h_C4"]
    R["c_after_10h"], R["c_after_3tau"] = 400 - 300 * math.exp(-10 / t4), 400 - 300 * math.exp(-3)
    R["valve_dC_per_h"] = (E + D - 4 * D) * 3600 / V
    CC = 4.0
    for _ in range(240):
        CC += (E + D - D * CC) * 360 / V
    R["valve_C_after_24h"] = CC
    for C in (2.0, 3.0, 4.0, 6.0, 8.0):
        R[f"B{C:.0f}"], R[f"M{C:.0f}"] = mk(C)["B"], mk(C)["M"]
    R["M4_m3_day"] = b4["M"] * 86400 / r
    R["M3_minus_M6_m3_day"] = (mk(3.0)["M"] - mk(6.0)["M"]) * 86400 / r
    R["short_all_latent_pct"], R["above_model_pct"] = 100 * (1 - E / w["E_latent"]), 100 * (w["E_latent"] / E - 1)
    # K16, K17 drops
    U, gap, ang, mu = c.ELIM["air_speed_m_s"], c.ELIM["gap_mm"] * 1e-3, math.radians(c.ELIM["bend_angle_deg"]), c.ELIM["mu_air_Pa_s"]
    crit = lambda U: math.sqrt(18 * mu * gap / (r * U * ang)) * 1e6
    R["d_crit_um"], R["d_crit_2U_um"] = crit(U), crit(2 * U)
    fr, ds = c.ELIM["droplet_mass_fraction"], c.ELIM["droplet_diameter_um"]
    num = [f / d ** 3 for f, d in zip(fr, ds)]
    for nb in (1, 2, 3, 4):
        cap = [m.eliminator_capture(d * 1e-6, U, 0.03, ang, gap, nb, r, mu)[0] for d in ds]
        R[f"bends{nb}_mass_pct"] = 100 * sum(f * x for f, x in zip(fr, cap))
        R[f"bends{nb}_number_escape_pct"] = 100 * sum(n * (1 - x) for n, x in zip(num, cap)) / sum(num)
    # life of a drop at ITS wet-bulb temperature: d(d^2)/dt = -8 D (rho_vs(T_wb) - rho_v)/rho_w
    for nm, T, wa in (("inlet", c.TDB, w_d), ("exit", b["T_out"], b["w_out"])):
        Tw = A.wetbulb(T, wa)
        rv = A.rh_from_w(T, wa) * c.psat(T) / (c.RV * (T + 273.15))
        k = 8 * c.ELIM["D_vapour_air_m2_s"] * (c.psat(Tw) / (c.RV * (Tw + 273.15)) - rv) / r
        for d in (20, 200):
            R[f"life_{nm}_{d}um_s"] = (d * 1e-6) ** 2 / k
    # K18 scale
    s = s49_g.scale(); Ch = c.ch48("balance.loop_mass_flow") * c.CP_PRIM; Cc = c.M_SEC * c.CW_SEC
    Cm, Cx = min(Ch, Cc), max(Ch, Cc)
    for k in (0.5, 1.0, 2.0):
        UA = s["area"] / (1 / s["U0"] + 1e-4 / k)
        kap = c.m48.eff_counter(UA / Cm, Cm / Cx) * Cm / Ch
        R[f"scale_k{k}_K"] = c.T_SEC_IN + (1 - kap) * c.ch48("balance.loop_temperature_rise") / kap - s["T0"]
    # K19 growth
    g = s49_h.washout()
    R["growth_24h"], R["growth_24h_diluted"] = math.exp(g["mu"] * 86400), math.exp((g["mu"] - g["dil"]) * 86400)
    R["even_doubling_h"] = math.log(2) / g["dil"] / 3600
    R["growth_ratio"], R["B_even"], R["B_even_over_E"] = g["ratio"], g["B_needed"], g["B_needed"] / E
    # K20 dead leg
    R["diffused_mm"] = math.sqrt(2 * c.BIO["molecular_diffusivity_m2_s"] * s49_h.deadleg()["tau"]) * 1e3
    # M4: fill resized with the marching model
    f = bis(lambda x: 30.0 - s49_d.run_duty(c.TDB, w_d, cf=x)["Tc"], 0.9, 1.3, 25)
    R["resize"] = f
    for tw in (10.0, 14.0, 26.0, 28.0):
        T = tw + c.TDB - c.TWB
        R[f"resized_{tw:.0f}"] = s49_d.run_duty(T, c.w_for_wetbulb(tw, T), cf=f)["Tc"] - tc(tw)
    # NIST Chemistry WebBook, saturation properties of water, opened 2026-12-24: h_v - h_l
    for T, tab in ((30.0, 2555.5 - 125.73), (40.0, 2573.5 - 167.53)):
        R[f"latent_{T:g}"], R[f"latent_{T:g}_over_table_pct"] = A.latent(T) / 1e3, 100 * (A.latent(T) / 1e3 / tab - 1)
    R["bill_all_heat_air_1K_MW"] = s49_a.G_REF * (A.cpa + w_d * A.cpv) / 1e6
    if save:
        _kv("l_b_extras", "short numbers", R)
    return R


if __name__ == "__main__":
    for f in (sat_table, two_tank, days, from_cool, separate, rules, poppe_paper, extras):
        f(True)
    print("l_b: ok")
