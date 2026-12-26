r"""Numbers that carry one question each: the table for 25 and 38 degrees, one contact with a
resin, how much dissolved aluminium the water can hold, a near cathode, the balanced air
load and its range, the stopped loop, the steps of the two production rates, and the hanger
of the puzzle.  Outputs expected/l_q_*.txt.  No limit, no set point, no recommendation."""
from __future__ import annotations

import contextlib
import io
import math

import common as c
from common import m, Report
import l_c, l_d, l_e, l_f, l_g, l_h, l_p
from homayoun.report import write_csv

DAY = 86400.0
YEAR = 365.25 * DAY
ETAQ = l_e.ETA * l_e.Q_P                           # m3/h through the bed, as cleaned water
K_H = ETAQ / c.V_REG                               # 1/h


def _q(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


# ---------------------------------------------------------------- lesson c2
def two_temperatures():
    r = Report()
    r.line("Lesson c2: every input of the conductivity sum at 25 and 38 C")
    out = {}
    for T in (25.0, c.T_POOL):
        L = c.lam_table(T)
        kh, ka = c.co2_const(T)
        co2, h, pH, b, oh = c.co2_water(T)
        kap = m.kappa_S_cm({"H": h, "HCO3": b, "OH": oh}, L) * 1e6
        out[T] = dict(L=L, kh=kh, ka=ka, co2=co2, h=h, pH=pH, kap=kap)
        r.line(f"--- {T:.0f} C")
        r.line("  " + "  ".join(f"{k} {v:.1f}" for k, v in L.items()))
        r.line(f"  K_H {kh:.4f}  Ka {ka:.3e}  CO2 {co2:.3e}  H+ {h:.3e}  pH {pH:.2f}  kappa {kap:.3f}")
        r.kv("  short sum (H+ and HCO3- only)", (L["H"] + L["HCO3"]) * h * 1e3, ".3f", "uS/cm")
    r.kv("the meter's 25 C reading of the 38 C water", out[c.T_POOL]["kap"] / 1.26, ".2f", "uS/cm")
    a = 1e-8
    kw = 10 ** (-c.pkw(25.0))
    h = (a + math.sqrt(a * a + 4 * kw)) / 2
    r.kv("1e-8 mol/L strong acid: pH", -math.log10(h), ".2f")
    r.kv("H+ alone at pH 5", c.LAM["H"] * 1e-8 * 1e6, ".2f", "uS/cm")
    r.kv("salt that alone gives 2.5 uS/cm", 2.5 / (c.LAM["Na"] + c.LAM["Cl"]) * 1e3, ".1f", "umol/L")
    r.kv("  its chloride", 2.5 / (c.LAM["Na"] + c.LAM["Cl"]) * c.IC["M_Cl_g_mol"], ".2f", "mg/L")
    for p in (0.5, 1.0):
        r.kv(f"detection limit {p} mg/L chloride", p / c.IC["M_Cl_g_mol"] * 1e3, ".0f", "umol/L")
    r.save(c.out("l_q_two_temperatures"))
    return out


# ---------------------------------------------------------------- lesson e
def contact():
    r = Report()
    K, C0, S = c.RES["K_Na_H"], c.CONTACT["C0_mmol_L"], c.CONTACT["sites_meq_L"]
    f = lambda x: (C0 * (1 - x) / S) / (1 - C0 * (1 - x) / S) * (1 - x) / x
    r.line("Lesson e: one contact of 1 L water (1 mmol salt) with resin of 10 meq")
    for x in (0.06, 0.07):
        r.kv(f"right side at x = {x}", f(x), ".2f")
    lo, hi = 1e-9, 1.0
    for _ in range(100):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if f(x) > K else (lo, x)
    r.kv("x that gives the selectivity", x, ".4f")
    r.kv("removed", (1 - x) * 100, ".1f", "%")
    r.kv("pH of the acid it leaves", -math.log10(C0 * (1 - x) * 1e-3), ".2f")
    r.save(c.out("l_q_contact"))
    return x


# ---------------------------------------------------------------- lessons d, d2, d3, d4, d5
def aluminium():
    r = Report()
    r.line("Lessons d to d5: dissolved aluminium, share of chloride, a near cathode")
    s5 = m.al_solubility(5.0, l_d.GIB)
    r.line("pH 5, gibbsite, mol/L: " + "  ".join(f"{x:.2e}" for x in s5))
    r.kv("sum", sum(s5), ".2e", "mol/L")
    r.kv("  as aluminium", sum(s5) * c.M_AL * 1e6, ".1f", "ug/L")
    r.kv("pH 4 over pH 5, sum", sum(m.al_solubility(4.0, l_d.GIB)) / sum(s5), ".0f")
    s6 = sum(m.al_solubility(6.0, l_d.GIB))
    r.kv("gibbsite at pH 6", s6 * c.M_AL * 1e6, ".3f", "ug/L")
    g_d = s6 * c.M_AL * ETAQ * 24 * 1e3
    r.kv("  carried to the bed per day", g_d, ".3f", "g/d")
    eq_g = s6 * ETAQ * 24 * 1e3 * 3
    r.kv("  equivalents at 3 per atom", eq_g, ".4f", "eq/d")
    fresh = sum(m.al_solubility(6.0, l_d.AMO)) * c.M_AL * ETAQ * 24 * 1e3
    r.kv("  same with fresh hydroxide", fresh, ".1f", "g/d")
    far = _q(l_d.faraday)
    r.kv("corroded per day", far["mass_d"], ".3f", "g/d")
    p38, _s = m.al_minimum(m.al_logk(c.SPEC, "gibbsite", c.T_POOL))
    r.kv("minimum at 38 C: pH", p38, ".2f")
    r.kv("  solubility", _s * c.M_AL * 1e6, ".2f", "ug/L")
    pm, sm = m.al_minimum(l_d.GIB)
    _pa, sa = m.al_minimum(l_d.AMO)
    r.kv("200 m3 at the minimum, gibbsite", sm * c.M_AL * c.V_REG * 1e3, ".2f", "g")
    r.kv("200 m3 at the minimum, fresh hydroxide", sa * c.M_AL * c.V_REG * 1e3, ".0f", "g")
    r.line()
    kap, dV = 2.5e-6, c.PIT["dV_V"]
    cl = c.PIT["Cl_bulk_ueq_L"] * 1e-9
    share = c.LAM["Cl"] * cl / kap
    r.kv("chloride share of the TOTAL current, 2.5 uS/cm", share, ".4f")
    dcl = share * kap * dV / (c.F * c.diff_m2_s("Cl") * 1e4)
    r.kv("extra chloride at the mouth", dcl * 1e9, ".1f", "umol/L")
    r.kv("  over the pool value", dcl / cl, ".0f")
    b = _q(l_d.pit)
    base = b["rows"][(2.5, 450)]
    r.kv("depth, far cathode, 0.3 V", base / 1e3, ".2f", "mm")
    out = {}
    for n in (2.0, 1.2):
        out[n] = base * math.sqrt(1 / (1 - 1 / n)) / 1e3
        r.kv(f"depth, cathode at {n} radii", out[n], ".2f", "mm")
    v1 = base * math.sqrt(1.0 / dV) / 1e3
    r.kv("depth, far cathode, 1 V", v1, ".2f", "mm")
    r.line()
    co2, h, pH, hco3, oh = c.co2_water(25.0)
    an = c.LAM["HCO3"] * hco3 + c.LAM["OH"] * oh
    ucl = c.PIT["Cl_bulk_ueq_L"] * 1e-6
    r.kv("anion current share of chloride", c.LAM["Cl"] * ucl / (an + c.LAM["Cl"] * ucl) * 100, ".0f", "%")
    r.kv("  with 0.5 ueq/L sulfate too", c.LAM["Cl"] * ucl / (an + (c.LAM["Cl"] + c.LAM["SO4"]) * ucl) * 100, ".0f", "%")
    r.kv("hydrogen if H+ takes the electrons", far["eq_d"] / 2 * 24.06, ".2f", "L/d")
    r.kv("share of the surface that perforates 0.38 mm in a year",
         far["p1"] * c.COR["j_uniform_uA_cm2"] * YEAR * 10 / c.CLAD_MM * 100, ".2f", "%")
    g = c.GRIESS["value"]
    r.kv("oxide, 10 C hotter (55 to 65 C)", math.exp(g["b_K"] * (1 / 328.15 - 1 / 338.15)), ".2f")
    r.kv("oxide mass over aluminium mass", l_f.M_BOE / c.M_AL, ".3f")
    r.save(c.out("l_q_aluminium"))
    return dict(eq_g=eq_g, share=share, dcl=dcl * 1e9, near=out, v1=v1)


# ---------------------------------------------------------------- lesson e4, e5
def air_load(kl):
    """CO2 load with the pool in balance between air and bed: (eq/d, C/Cs)."""
    sat = c.co2_water(c.T_POOL)[0] * 1e3
    kA = kl * c.A_SURF * 3600.0
    x = kA / (kA + ETAQ)
    return kA * (1 - x) * sat * 24.0, x


def loads():
    r = Report()
    b = _q(l_e.load)
    g = _q(aluminium)["eq_g"]
    r.line("Lessons e4, e5: the ionic load with the balance of the lesson, and its range")
    kls = dict(low=c.KL["kL_low_m_s"], lake=b["kl"], high=c.KL["kL_high_m_s"])
    air = {}
    for nm, kl in kls.items():
        a, x = air_load(kl)
        air[nm] = a
        r.line(f"  {nm:5s} kL {kl:.2e} m/s  kL A {kl * c.A_SURF * 3600:.3f} m3/h  C/Cs {x:.3f}  air {a:.4f} eq/d")
    mk, cor = b["mk"], b["cor"]
    lo, mid, hi = air["low"] + mk + g, air["lake"] + mk + cor, air["high"] + mk + cor
    base = air["low"] + mk + cor
    r.kv("make-up, corrosion upper, gibbsite", f"{mk:.4f}, {cor:.4f}, {g:.4f}", "", "eq/d")
    r.kv("low end", lo, ".4f", "eq/d")
    r.kv("low air with the upper corrosion", base, ".4f", "eq/d")
    r.kv("middle", mid, ".4f", "eq/d")
    r.kv("high end", hi, ".4f", "eq/d")
    r.kv("ceiling, no gas left in the water", b["tot_hi"], ".4f", "eq/d")
    r.kv("air grows by", air["high"] / air["low"], ".1f")
    r.kv("sum grows by", hi / base, ".1f")
    s = air["low"] / base
    r.kv("  share of air at the base", s, ".3f")
    r.kv("  1 + (n - 1) s", 1 + (air["high"] / air["low"] - 1) * s, ".2f")
    r.kv("corrosion current x 0.1 and x 10", f"{air['low'] + mk + cor / 10:.4f} to {air['low'] + mk + cor * 10:.4f}", "", "eq/d")
    r.kv("make-up x 10", air["low"] + mk * 10 + cor, ".4f", "eq/d")
    j = (l_e.LOAD55 - air["low"] - mk) / cor * c.COR["j_uniform_uA_cm2"]
    r.kv("j that gives 0.05 with the low kL", j, ".3f", "uA/cm2")
    r.line()
    kc, ka = c.SITES["cation_eq_L"], c.SITES["anion_eq_L"]
    each = l_e.V_BED * kc * ka / (kc + ka)
    u = 1 - c.MTZ["t_mt_s"] / 28.8
    an, cat = air["lake"] + mk, cor + mk
    life = u * each / an
    r.kv("mixed bed 20 L, equal sites: of each kind", each, ".1f", "eq")
    r.kv("load on anion sites, cation sites", f"{an:.3f}, {cat:.3f}", "", "eq/d")
    r.kv("front of the anion resin at the outlet after", life, ".0f", "d")
    r.kv("front of the cation resin", u * each / cat, ".0f", "d")
    r.kv("the simple count (36 eq, one capacity)", u * 36 / mid, ".0f", "d")
    r.kv("  its anion load alone", u * 36 / an, ".0f", "d")
    r.kv("anion front over the range of the air", f"{u * each / (air['high'] + mk):.0f} to {u * each / (air['low'] + mk):.0f}", "", "d")
    r.kv("70 % of the anion sites", 0.7 * each / an, ".0f", "d")
    r.line()
    sat = c.co2_water(c.T_POOL)[0]
    ka1 = c.co2_const(c.T_POOL)[1]
    kA = kls["lake"] * c.A_SURF * 3600.0
    a_, b_ = 0.0, sat
    for _ in range(200):
        C = (a_ + b_) / 2
        if kA * (sat - C) > ETAQ * (C + math.sqrt(ka1 * C)):
            a_ = C
        else:
            b_ = C
    r.kv("with bicarbonate taken too: C/Cs", C / sat, ".3f")
    r.kv("  air load", kA * (sat - C) * 1e3 * 24, ".3f", "eq/d")
    r.kv("  the most it can still grow", 1 / (1 - C / sat), ".2f")
    r.kv("film thickness D/kL", c.diff_m2_s("CO2", c.T_POOL) / kls["lake"] * 1e3, ".2f", "mm")
    r.kv("CO2 comes back with V/(kL A)", c.V_REG / kA / 24, ".0f", "d")
    r.save(c.out("l_q_loads"))
    return dict(air=air, mk=mk, cor=cor, gib=g, lo=lo, mid=mid, hi=hi, base=base, each=each, life=life, an=an, cat=cat,
                simple=u * 36 / mid)


# ---------------------------------------------------------------- lessons e2, e3, g, g2, g3, h
def stopped():
    r = Report()
    r.line("Lesson g2: days after the loop stops, activity over its steady value")
    k = K_H * 24.0
    days = (1.0, 3.0, 10.0, 30.0)
    rows = {"target": [1 + k * t for t in days]}
    r.line("days                 " + "".join(f"{t:8.0f}" for t in days))
    r.line("target atoms         " + "".join(f"{x:8.2f}" for x in rows["target"]))
    for n in ("Mn-56", "Co-60", "Na-24"):
        L = c.lam_of(n) * DAY
        grow, const = [], []
        for t in days:
            e = math.exp(-L * t)
            # dn/dt = (L + k)(1 + k t) - L n,  n(0) = 1
            p = (L + k) / L
            grow.append(p * (1 + k * t) - p * k / L + (1 - p + p * k / L) * e)
            const.append(p + (1 - p) * e)
        rows[n], rows[n + " R"] = grow, const
        r.line(f"{n} from water     " + "".join(f"{x:8.2f}" for x in grow))
        r.line(f"{n} constant R     " + "".join(f"{x:8.2f}" for x in const))
    r.save(c.out("l_q_stopped"))
    return dict(days=days, rows=rows)


def rates():
    r = Report()
    a = _q(l_g.act)
    phi = a["eff"]["register"]["phi"]
    r.line("Lessons g and g3: the two production rates, step by step")
    s, I = c.xs_b("Co-59"), c.xs_b("Co-59", "I_g")
    r.kv("effective flux", phi, ".3e", "1/(cm2 s)")
    r.kv("Co-59: table value, factor, product", f"{s:.1f}, {c.west():.3f}, {s * c.west():.1f}", "", "b")
    q = c.PHI_E_LETH / c.PHI_TH
    r.kv("resonance integral, flux ratio, product", f"{I:.0f}, {q:.3f}, {I * q:.1f}", "", "b")
    r.kv("sum, rate", f"{s * c.west() + I * q:.1f} b, {(s * c.west() + I * q) * 1e-24 * phi:.2e} 1/s")
    nH = 2.0 * c.NA / (2.0 * c.M_H + c.M_O) * c.V_REG * 1e6
    sd = c.xs_b("H-2", "sigma_a") * c.west()
    r.kv("hydrogen atoms, deuterium atoms in 200 m3", f"{nH:.3e}, {nH * c.X_D:.3e}")
    r.kv("deuterium cross section, warm water", sd * 1e3, ".3f", "mb")
    Nd = nH * c.X_D * sd * 1e-24 * phi
    r.kv("tritium atoms per second", Nd, ".2e", "1/s")
    t = _q(l_g.tritium)
    kE = t["res"]["register"]["kE"]
    r.kv("time constant 1/(lambda + kE)", 1 / (t["lamT"] + kE) / YEAR, ".3f", "a")
    Vr = c.HANG["reflector_water_m3"]
    r.kv("mean flux from 0.1 m3 at the core flux", c.PHI_TH * Vr / c.V_REG, ".2e", "1/(cm2 s)")
    r.kv("  source grows by", 1 + c.PHI_TH * Vr / c.V_REG / phi, ".1f")
    r.kv("  with 1e10 over all the pool", 1 + c.POOL_FLUX / phi, ".1f")
    r.line()
    LNa = c.lam_of("Na-24")
    ks = K_H / 3600
    r.kv("Na-24: lambda, share of the resin", f"{LNa:.2e} 1/s, {ks / (ks + LNa) * 100:.0f} %")
    r.line()
    r.line("Lessons e2, e3, h")
    r.kv("water through the bed in 645 d", l_e.Q_P * 24 * 645, ".0f", "m3")
    r.kv("  in pool volumes", l_e.Q_P * 24 * 645 / c.V_REG, ".0f")
    r.kv("constant source, share reached in 48 h", (1 - math.exp(-K_H * 48)) * 100, ".0f", "%")
    r.kv("  95 % after", math.log(20) / K_H, ".0f", "h")
    r.kv("start 10, source for 4, after 48 h", 4 + 6 * math.exp(-K_H * 48), ".1f")
    r.kv("second bed behind the first: efficiency, time", f"{1 - 0.1 ** 2:.2f}, {(1 - 0.9 / 0.99) * 100:.0f} % shorter")
    h = _q(l_h.resin)
    eb, eg = l_h.energies_MeV("Co-60")
    A = h["A"]["Co-60"]
    r.kv("Co-60: decays/s, electron, photon", f"{A:.3e}, {eb:.3f}, {eg:.2f} MeV")
    r.kv("  power taken by the resin", A * (eb + 0.1 * eg) * l_h.MEV_J * 1e6, ".1f", "uW")
    r.save(c.out("l_q_rates"))
    return dict(tau_T=1 / (t["lamT"] + kE) / YEAR)


# ---------------------------------------------------------------- the hanger
def hanger():
    P, H = c.PUZ, c.HANG
    r = Report()
    r.line("The puzzle: one still pool, plates above one another")
    v = l_p.v_s(P["grain_um"])
    mg = P["rho_grain"] * 1e3 * math.pi / 6 * (P["grain_um"] * 1e-6) ** 3 * 1e3
    still = P["dust_mg_L"] * P["depth_still_m"] * 0.1
    r.kv("still pool: dust on the upper face", still, ".2f", "mg/cm2")
    r.kv("  grains of 10 um", still / mg, ".2e", "1/cm2")
    r.kv("time through 5 m", P["depth_still_m"] / v / 3600, ".1f", "h")
    r.kv("mixed by slow convection: settled after one such time", (1 - math.exp(-1)) * 100, ".0f", "%")
    r.kv("  settled after 48 h", (1 - math.exp(-48 / (P["depth_still_m"] / v / 3600))) * 100, ".1f", "%")
    r.line()
    r.line("the shadow: water that drifts sideways through the gap brings grains in")
    W, g = H["plate_width_m"], H["gap_m"]
    r.line("grain um   v_s mm/s   ends at, mm/s   grains at 0.1   at 1 mm/s")
    sh = {}
    for d in (10.0, 20.0, 50.0):
        vs = l_p.v_s(d)
        u1 = vs * W / g
        sh[d] = u1
        r.line(f"{d:6.0f}   {vs * 1e3:7.2f}   {u1 * 1e3:10.1f}            {min(1, 1e-4 / u1):8.3f}         {min(1, 1e-3 / u1):8.3f}")
    r.line()
    r.line("the circulating pool")
    f = v * c.A_SURF
    share = f / (f + l_p.ETA_Q)
    dep = share * P["dust_mg_L"] * c.V_REG / c.A_SURF * 0.1
    r.kv("share that settles", share * 100, ".0f", "%")
    r.kv("on each cm2 of the floor", dep, ".2f", "mg/cm2")
    r.kv("  grains", dep / mg, ".2e", "1/cm2")
    r.kv("mean speed of the water, 1000 m3/h over 24 m2", c.Q_LOOP / c.A_SURF * 100, ".1f", "cm/s")
    tau, nu = H["lift_stress_Pa"], l_p.MU / l_p.RHO
    u = (tau / (0.332 * l_p.RHO) * math.sqrt(W / 2 / nu)) ** (2 / 3)
    r.kv("speed along the plate that gives 0.04 Pa at its middle", u * 100, ".0f", "cm/s")
    r.kv("  for twice the stress (adhesion)", u * 2 ** (2 / 3) * 100, ".0f", "cm/s")
    r.line()
    r.line("what the meter sees of 1 mg/L")
    ceq = P["dust_mg_L"] * P["soluble_fraction"] / P["M_eq_soluble"] * 1e3
    r.kv("2 % dissolves: ueq/L, uS/cm", f"{ceq:.2f}, {ceq * P['lam_soluble'] * 1e-3:.3f}")
    r.kv("half dissolves", l_p.meter_shift(0.5), ".1f", "uS/cm")
    lamCa = c.lam_ion("Ca")
    for nm, M in (("calcium carbonate", 100.09), ("cement, 63 % CaO", 56.08 / 0.63)):
        r.kv(f"all dissolves, {nm}", 2.0 / M * (lamCa + c.LAM["HCO3"]) * P["dust_mg_L"], ".1f", "uS/cm")
    r.kv("15 months of the published 1.5 and 195", f"{1.5 * 15:.0f} and {195 * 15:.0f}", "", "ug/cm2")
    r.save(c.out("l_q_hanger"))
    return dict(still=still, stirred=dep, u=u, shadow=sh)


def figdata():
    s = stopped()
    write_csv("diagrams/data/ch50-stopped.csv", ["d", "target", "co", "na"],
              [[t, a, b, n] for t, a, b, n in zip(s["days"], s["rows"]["target"], s["rows"]["Co-60"], s["rows"]["Na-24 R"])])


if __name__ == "__main__":
    two_temperatures(); contact(); aluminium(); loads(); stopped(); rates(); hanger()
