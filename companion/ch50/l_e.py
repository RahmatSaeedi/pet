r"""Lessons e: ion-exchange equilibrium (e), the front in the bed (e2), the purification
loop as a well-mixed tank (e3), the ionic load budget (e4).  Outputs expected/l_e_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report

RB = c.RESIN55                                   # Chapter 55's bed, read live
KAPPA, V_BED = RB["capacity_eq_per_L"], RB["bed_volume_L"]
Q_P, ETA = RB["bypass_flow_m3_h"], RB["removal_eff"]
LOAD55, F_REP = RB["ionic_load_eq_per_d"], RB["replace_at_fraction_capacity"]
K = c.RES["K_Na_H"]


def equilibrium():
    r = Report()
    r.line("Lesson e: one equilibrium contact of Na+ with H-form resin (A-986)")
    rQ = c.RES["resin_to_solution_ratio"] * KAPPA
    C0 = c.RES["C0_cation_only_eq_L"]
    r.kv("resin capacity per solution volume r Q", rQ, ".4f", "eq/L")
    r.kv("feed Na+ (cation-only bed)", C0, ".1e", "eq/L")
    r.kv("selectivity coefficient K", K, ".2f")
    x = m.stage_remaining_fraction(K, C0, rQ)
    y = C0 * (1 - x) / rQ
    r.kv("solution fraction left, one stage x", x, ".5f")
    r.kv("cut per stage 1/x", 1.0 / x, ".2f")
    r.kv("resin Na fraction y", y, ".5f")
    r.kv("check K = y/(1-y) (1-x)/x", y / (1 - y) * (1 - x) / x, ".5f")
    r.kv("H+ in the solution after the stage", C0 * (1 - x), ".3e", "eq/L")
    r.line()
    r.line("stages in series (each on fresh resin): Na fraction left")
    for n in (1, 2, 3, 5):
        r.line(f"  {n} stage(s): {x ** n:.3e}")
    r.line()
    yend = c.RES["y_end"]
    r.line("the same resin whose Na fraction is y = 0.05 at the outlet:")
    cat_only = m.mixed_bed_leakage(yend, C0, K)
    mixed = m.mixed_bed_leakage(yend, 1.0e-7, K)
    r.kv("  cation-only, H+ held at the feed level", cat_only, ".3e", "eq/L")
    r.kv("  mixed bed, H+ held at 1e-7 eq/L", mixed, ".3e", "eq/L")
    r.kv("  ratio cation-only / mixed", cat_only / mixed, ".3e")
    r.kv("  mixed-bed leakage as Na mass", mixed * c.IC["M_Na_g_mol"] * 1e6, ".4f", "ug/L")
    r.kv("  mixed-bed leakage as conductivity", mixed * c.LAM["Na"] * 1e-3 * 1e6, ".2e", "uS/cm")
    r.save(c.out("l_e_equilibrium"))
    return dict(x=x, cat_only=cat_only, mixed=mixed)


def front():
    r = Report()
    r.line("Lesson e2: the front, the empty-bed contact time and the capacity used (A-987)")
    r.line("(bed, flow and load are Chapter 55's A-1085, read by name)")
    ebct = V_BED / (Q_P * 1000.0) * 3600.0
    r.kv("bed volume", V_BED, ".1f", "L")
    r.kv("bypass flow", Q_P, ".1f", "m3/h")
    r.kv("bed volumes per hour", Q_P * 1000.0 / V_BED, ".1f", "1/h")
    r.kv("empty-bed contact time", ebct, ".2f", "s")
    tmt = c.MTZ["t_mt_s"]
    u = m.mtz_utilisation(tmt, ebct)
    r.kv("mass-transfer time (A-987)", tmt, ".1f", "s")
    r.kv("front width / bed length  t_mt/EBCT", tmt / ebct, ".3f")
    r.kv("capacity used at breakthrough", u, ".4f")
    t_front = m.bed_life_d(u, KAPPA, V_BED, LOAD55)
    t_55 = m.bed_life_d(F_REP, KAPPA, V_BED, LOAD55)
    r.kv("life with the front model", t_front, ".1f", "d")
    r.kv("life at Chapter 55's changeout fraction", t_55, ".1f", "d")
    r.kv("Chapter 55's fraction", F_REP, ".2f")
    t_imp = 2.0 * ebct * (1.0 - F_REP)
    r.kv("t_mt that Chapter 55's fraction would imply", t_imp, ".2f", "s")
    r.line()
    r.line("flow through the same bed")
    r.line("Q m3/h   EBCT s   t_mt/EBCT   used")
    for q in (2.5, 5.0, 10.0, 20.0):
        e = V_BED / (q * 1000.0) * 3600.0
        r.line(f"{q:7.1f}  {e:7.2f}  {tmt / e:9.3f}  {m.mtz_utilisation(tmt, e):6.3f}")
    r.save(c.out("l_e_front"))
    return dict(ebct=ebct, u=u, t_front=t_front, t_55=t_55, t_imp=t_imp)


def loop():
    r = Report()
    r.line("Lesson e3: the purification loop as a well-mixed tank with removal")
    r.line("(bypass flow and removal efficiency from Chapter 55's A-1085)")
    Q = Q_P / 3600.0
    out = {}
    r.line(f"flow {Q_P} m3/h, efficiency per pass {ETA}")
    r.line("pool volume     V m3  turnover h  removal 1/h   e-fold h  10x h  100x h")
    for name, V in c.VOLUMES:
        k = m.removal_rate_per_s(ETA, Q, V) * 3600.0
        out[name] = dict(V=V, k=k)
        r.line(f"{name:11s} {V:9.1f}  {V / Q_P:9.2f}  {k:10.5f}  {1 / k:8.2f}  "
               f"{m.time_to_factor(10, k):6.2f}  {m.time_to_factor(100, k):6.2f}")
    r.line()
    r.kv("geometry volume / register volume", c.V_GEOM / c.V_REG, ".3f")
    r.kv("clean-up time ratio (same ratio, tau ~ V)", out["geometry"]["V"] / out["register"]["V"], ".3f")
    r.line()
    r.line("steady state for a long-lived species fed at S (Bq/s): C = S / (eta Q)")
    for name, V in c.VOLUMES:
        S = 1.0
        C = m.steady_concentration(S, m.removal_rate_per_s(ETA, Q, V), 0.0, V)
        r.line(f"  {name:9s} C = {C:.1f} Bq/m3 per Bq/s, inventory C V = {C * V:.1f} Bq per Bq/s")
    r.line()
    r.line("two beds in series, each with eta = 0.9")
    r.kv("  one pass", ETA, ".3f")
    r.kv("  two passes", 1 - (1 - ETA) ** 2, ".3f")
    r.save(c.out("l_e_loop"))
    return out


def load():
    r = Report()
    r.line("Lesson e4: the ionic load budget of the pool (A-985, A-988, A-989)")
    co2_sat = c.co2_water(c.T_POOL)[0] * 1.0e3        # mol/m3
    r.kv("saturation CO2 in the pool", co2_sat, ".4f", "mol/m3")
    r.kv("surface of the pool", c.A_SURF, ".1f", "m2")
    kl = c.kL_lake(c.T_POOL)
    kA, eQ = kl * c.A_SURF * 3600.0, ETA * Q_P          # both m3/h
    r.kv("lake transfer velocity at 38 C", kl, ".3e", "m/s")
    r.kv("k A against eta Q", f"{kA:.3f} and {eQ:.2f}", "", "m3/h")
    frac = kA / (kA + eQ)
    r.kv("pool CO2 over its saturation, kA/(kA + eta Q)", frac, ".4f")
    ceil = m.co2_load_eq_d(kl, co2_sat, c.A_SURF)
    lake = ceil * (1.0 - frac)
    r.kv("CO2 ceiling with the lake value", ceil, ".4f", "eq/d")
    r.kv("CO2 load with the lake value", lake, ".4f", "eq/d")
    _c, _h, _p, _b, _o = c.co2_water(c.T_POOL, c.P_CO2 * frac)
    lt = c.lam_table(c.T_POOL)
    r.kv("pH of the pool at that CO2 level, no other ion", _p, ".3f")
    r.kv("its conductivity at 38 C", (lt["H"] * _h + lt["HCO3"] * _b + lt["OH"] * _o) * 1e3, ".4f", "uS/cm")
    lo = m.co2_load_eq_d(c.KL["kL_low_m_s"], co2_sat, c.A_SURF)
    hi = m.co2_load_eq_d(c.KL["kL_high_m_s"], co2_sat, c.A_SURF)
    r.kv("CO2 ceiling, quiet surface kL 1e-6 m/s", lo, ".4f", "eq/d")
    r.kv("CO2 ceiling, stirred surface kL 2e-5 m/s", hi, ".4f", "eq/d")
    E = c.evaporation_m3_d(38.0)
    r.kv("evaporation at 38 C (Chapter 48 code)", E, ".4f", "m3/d")
    mk = m.makeup_load_eq_d(E, c.MK["makeup_uS_cm"], c.MK["lam_mean_S_cm2_eq"])
    r.kv("make-up carries (1 uS/cm water)", mk, ".5f", "eq/d")
    cor = c.corrosion_budget()
    r.kv("corrosion of the clad at 0.1 uA/cm2", cor["eq_d"], ".4f", "eq/d")
    r.line()
    tot_lo, tot_hi = lo + mk + cor["eq_d"], hi + mk + cor["eq_d"]
    tot = lake + mk + cor["eq_d"]
    r.kv("sum with the lake value", tot, ".4f", "eq/d")
    r.kv("  bed life at that load", m.bed_life_d(F_REP, KAPPA, V_BED, tot), ".1f", "d")
    r.kv("  same, up to breakthrough (e2)", m.bed_life_d(1 - 3.0 / 28.8, KAPPA, V_BED, tot), ".1f", "d")
    r.kv("sum, quiet-surface ceiling", tot_lo, ".4f", "eq/d")
    r.kv("sum, stirred-surface ceiling", tot_hi, ".4f", "eq/d")
    r.kv("Chapter 55's classroom load", LOAD55, ".4f", "eq/d")
    r.kv("ratio of the two ceilings to Chapter 55 (low)", tot_lo / LOAD55, ".3f")
    r.kv("ratio of the two ceilings to Chapter 55 (high)", tot_hi / LOAD55, ".3f")
    r.line()
    r.line("bed life (Chapter 55's bed, its changeout fraction) at each load")
    for nm, ld in (("Chapter 55", LOAD55), ("quiet ceiling", tot_lo), ("stirred ceiling", tot_hi)):
        r.line(f"  {nm:16s} {ld:8.4f} eq/d  -> {m.bed_life_d(F_REP, KAPPA, V_BED, ld):8.1f} d")
    r.line()
    r.line("shares of the quiet-surface sum")
    for nm, v in (("CO2", lo), ("make-up", mk), ("corrosion", cor["eq_d"])):
        r.line(f"  {nm:10s} {v / tot_lo * 100:6.1f} %")
    r.save(c.out("l_e_load"))
    return dict(lo=lo, hi=hi, mk=mk, cor=cor["eq_d"], tot_lo=tot_lo, tot_hi=tot_hi, E=E, lake=lake, tot=tot, frac=frac, kl=kl)


def gap():
    """Lesson e5: two bed lives (504 d and 645 d) and the single input that separates them."""
    import l_h
    r = Report()
    r.line("Lesson e5: why the front model (645 d) and Chapter 55 (504 d) differ")
    ebct = V_BED / (Q_P * 1000.0 / 3600.0)
    t_mt = c.MTZ["t_mt_s"]
    u_f = m.mtz_utilisation(t_mt, ebct)
    life_f = m.bed_life_d(u_f, KAPPA, V_BED, LOAD55)
    life_55 = m.bed_life_d(F_REP, KAPPA, V_BED, LOAD55)
    t_imp = 2.0 * ebct * (1.0 - F_REP)
    slope = -KAPPA * V_BED / (2.0 * ebct * LOAD55)
    r.kv("empty-bed contact time", ebct, ".2f", "s")
    r.kv("our mass-transfer time", t_mt, ".2f", "s")
    r.kv("t_mt implied by Chapter 55's 0.70", t_imp, ".2f", "s")
    r.kv("ratio implied / ours", t_imp / t_mt, ".3f")
    r.kv("difference in t_mt", t_imp - t_mt, ".2f", "s")
    r.kv("slope d(life)/d(t_mt)", slope, ".3f", "d/s")
    r.kv("slope x difference", slope * (t_imp - t_mt), ".2f", "d")
    r.kv("life, front model minus Chapter 55", life_f - life_55, ".2f", "d")
    r.kv("life, front model", life_f, ".2f", "d")
    r.kv("life, Chapter 55", life_55, ".2f", "d")
    r.kv("third reading: 70 % of the front-model life", F_REP * life_f, ".2f", "d")
    r.kv("  that reading minus Chapter 55", F_REP * life_f - life_55, ".2f", "d")
    r.line()
    r.line("the same ratio read as a flow: Q that gives u = 0.70 with t_mt = 3 s")
    ebct70 = t_mt / (2.0 * (1.0 - F_REP))
    q70 = V_BED / ebct70 * 3.6
    r.kv("EBCT needed", ebct70, ".2f", "s")
    r.kv("flow needed", q70, ".2f", "m3/h")
    r.kv("ratio to the bypass flow", q70 / Q_P, ".3f")
    r.line()
    r.line("what the choice changes downstream (Chapter 55's three nuclides)")
    r.line("                 life d   per year   kg/a   L/a    Co-60 MBq   total MBq")
    for nm, life in (("Chapter 55", life_55), ("front model", life_f)):
        A = l_h.loaded_activity(life * 86400.0)
        n_y = 365.25 / life
        r.line(f"{nm:14s} {life:7.1f}  {n_y:8.4f} {V_BED * n_y * c.RDOSE['bulk_density_kg_L']:6.2f} "
               f"{V_BED * n_y:6.2f}  {A['Co-60'] / 1e6:9.2f}  {sum(A.values()) / 1e6:9.2f}")
    A5 = sum(l_h.loaded_activity(life_55 * 86400.0).values())
    Af = sum(l_h.loaded_activity(life_f * 86400.0).values())
    r.kv("activity at changeout, front / Chapter 55", Af / A5, ".4f")
    r.kv("life, front / Chapter 55", life_f / life_55, ".4f")
    r.kv("activity removed per YEAR, front / Chapter 55", (Af / life_f) / (A5 / life_55), ".4f")
    r.save(c.out("l_e_gap"))
    return dict(life_f=life_f, life_55=life_55, t_imp=t_imp)


def bracket():
    """Lesson e6: what makes the ionic-load bracket 9 times wide, and what would reach 0.05."""
    import l_h
    r = Report()
    r.line("Lesson e6: the width of the ionic-load bracket (A-985, A-988, A-989)")
    co2_sat = c.co2_water(c.T_POOL)[0] * 1.0e3
    lo = m.co2_load_eq_d(c.KL["kL_low_m_s"], co2_sat, c.A_SURF)
    hi = m.co2_load_eq_d(c.KL["kL_high_m_s"], co2_sat, c.A_SURF)
    E = c.evaporation_m3_d(38.0)
    mk = m.makeup_load_eq_d(E, c.MK["makeup_uS_cm"], c.MK["lam_mean_S_cm2_eq"])
    cor = c.corrosion_budget()["eq_d"]
    fixed = mk + cor
    t_lo, t_hi = lo + fixed, hi + fixed
    r.kv("the two ends", f"{t_lo:.4f} and {t_hi:.4f}", "", "eq/d")
    r.kv("width ratio hi/lo", t_hi / t_lo, ".3f")
    r.kv("kL ratio hi/lo", c.KL["kL_high_m_s"] / c.KL["kL_low_m_s"], ".1f")
    r.kv("terms that do not move with kL (make-up + corrosion)", fixed, ".4f", "eq/d")
    r.kv("1 + (kL ratio - 1) x CO2_lo / total_lo", 1 + (c.KL["kL_high_m_s"] / c.KL["kL_low_m_s"] - 1) * lo / t_lo, ".3f")
    r.kv("share of the total change carried by CO2", (hi - lo) / (t_hi - t_lo), ".4f")
    r.line()
    r.line("what would reach Chapter 55's 0.05 eq/d?  (one input at a time)")
    kl_need = (LOAD55 - fixed) / (co2_sat * c.A_SURF * 86400.0)
    r.kv("kL needed (j = 0.1)", kl_need, ".3e", "m/s")
    r.kv("ratio to the quiet end", kl_need / c.KL["kL_low_m_s"], ".3f")
    j_need = (LOAD55 - lo - mk) / cor * c.COR["j_uniform_uA_cm2"]
    r.kv("j needed (kL = 1e-6)", j_need, ".4f", "uA/cm2")
    r.kv("ratio to the assumed j", j_need / c.COR["j_uniform_uA_cm2"], ".3f")
    r.line()
    r.line("what the bracket does to the bed and its waste (Chapter 55's bed)")
    r.line("load eq/d  life d  per year  L/a   kg/a   MBq/changeout  MBq/a  MBq/L")
    for ld in (t_lo, LOAD55, t_hi):
        life = m.bed_life_d(F_REP, KAPPA, V_BED, ld)
        n_y = 365.25 / life
        A = sum(l_h.loaded_activity(life * 86400.0).values()) / 1e6
        r.line(f"{ld:8.4f} {life:7.1f} {n_y:7.3f} {V_BED * n_y:7.2f} "
               f"{V_BED * n_y * c.RDOSE['bulk_density_kg_L']:6.2f} {A:10.2f} {A * n_y:10.2f} {A / V_BED:8.3f}")
    R_tot = sum(cb * Q_P * ETA / 3600.0 for cb in c.RESIN55["c_pool_Bq_m3"].values())
    r.kv("collected per year with no decay on the bed (R x year)", R_tot * 365.25 * 86400.0 / 1e6, ".2f", "MBq/a")
    r.line()
    r.line("the corners if j is also moved (0.01 and 1.0 uA/cm2)")
    j_lo = c.corrosion_budget(0.01)["eq_d"]
    j_hi = c.corrosion_budget(1.0)["eq_d"]
    c_lo = lo + mk + j_lo
    c_hi = hi + mk + j_hi
    r.kv("low corner (kL 1e-6, j 0.01)", c_lo, ".4f", "eq/d")
    r.kv("high corner (kL 2e-5, j 1.0)", c_hi, ".4f", "eq/d")
    r.kv("corner ratio", c_hi / c_lo, ".1f")
    r.kv("Chapter 55's load / low corner", LOAD55 / c_lo, ".3f")
    r.kv("bed life at the low corner", m.bed_life_d(F_REP, KAPPA, V_BED, c_lo), ".1f", "d")
    r.line()
    r.line("one-at-a-time swings of the quiet-surface total")
    base = t_lo
    sw = {
        "kL 1e-6 -> 2e-5": t_hi - base,
        "j 0.01 -> 1.0": cor * 10.0 - cor * 0.1,
        "make-up 1 -> 10 uS/cm": mk * 9.0,
    }
    for k_, v_ in sw.items():
        r.line(f"  {k_:24s} {v_:8.4f} eq/d  ({v_ / base:6.2f} of the quiet total)")
    r.save(c.out("l_e_bracket"))
    return dict(kl_need=kl_need, j_need=j_need)


if __name__ == "__main__":
    equilibrium()
    front()
    loop()
    load()
    gap()
    bracket()
