r"""Lessons g: activation of what the water carries (g), the activity balance of the
pool (g2), tritium (g3).  Outputs expected/l_g_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report, data

RB = c.RESIN55
Q_P, ETA = RB["bypass_flow_m3_h"], RB["removal_eff"]
CONC55 = RB["c_pool_Bq_m3"]
T_CORE = c.H_ACTIVE_M / c.V_CHANNEL
V_CORE_WATER = c.Q_LOOP * T_CORE
LN_WIDTH = math.log(c.E_HI_EV / c.E_LO_EV)
PHI_E_LETH = c.PHI_E_LETH
YEAR = 365.25 * 86400.0


def k_rem(V: float) -> float:
    return m.removal_rate_per_s(ETA, Q_P / 3600.0, V)


def act():
    r = Report()
    r.line("Lesson g: what a dissolved atom 'sees' of the core flux (A-991)")
    r.kv("active height (benchmark, tag b)", c.H_ACTIVE_M, ".3f", "m")
    r.kv("channel velocity (Chapter 20 hand-over)", c.V_CHANNEL, ".4f", "m/s")
    r.kv("core transit time t_c = H/v", T_CORE, ".4f", "s")
    r.kv("loop flow", c.Q_LOOP * 3600.0, ".1f", "m3/h")
    r.kv("water inside the core at any moment", V_CORE_WATER, ".4f", "m3")
    r.kv("core thermal group flux (benchmark, tag b)", c.PHI_TH, ".4e", "n/(cm2 s)")
    r.line()
    r.line("pool volume   f_core = Q t_c / V   effective flux n/(cm2 s)   pass rate 1/h")
    eff = {}
    for name, V in c.VOLUMES:
        f = m.core_fraction(c.Q_LOOP, T_CORE, V)
        eff[name] = dict(f=f, phi=c.PHI_TH * f, V=V)
        r.line(f"{name:9s} {V:6.1f}   {f:.4e}   {c.PHI_TH * f:.4e}   {c.Q_LOOP * 3600.0 / V:6.3f}")
    r.line()
    r.line("epithermal field (Chapter 10 group 2 per unit lethargy)")
    r.kv("lethargy width ln(5531/0.625)", LN_WIDTH, ".3f")
    r.kv("phi_epi per unit lethargy", PHI_E_LETH, ".4e", "n/(cm2 s)")
    r.line()
    f = eff["register"]["f"]
    phi = eff["register"]["phi"]
    r.line("capture on one dissolved atom, 200 m3 (Maxwell factor, plus 1/E part)")
    r.line("target    sigma b   I b    rate per atom 1/s   epithermal gain")
    out = {}
    for nm, label in (("Co-59", "Co-60"), ("Zn-64", "Zn-65"), ("Mn-55", "Mn-56"), ("Al-27", "Al-28")):
        s_b, I_b = c.xs_b(nm, "sigma_g"), c.xs_b(nm, "I_g")
        rate = m.activation_rate_per_atom(c.capture_cm2(nm), c.PHI_TH, f)
        gain = m.epithermal_gain(I_b, s_b * c.west(), PHI_E_LETH, c.PHI_TH)
        out[nm] = dict(sigma=s_b, I=I_b, rate=rate, gain=gain)
        r.line(f"{nm:6s}  {s_b:8.3f} {I_b:7.2f}   {rate:.4e}        +{gain * 100:5.1f} %")
    r.kv("Maxwell factor sqrt(pi)/2 sqrt(293.6/T), 38 C", c.west(), ".4f")
    r.line()
    r.line("1 ug of dissolved Co-59 (one atom's rate above, no removal yet)")
    N = m.n_atoms(1e-6, c.M_CO, c.NA)
    r.kv("atoms of Co-59 in 1 ug", N, ".4e")
    r.kv("Co-60 atoms made per second", N * out["Co-59"]["rate"], ".4e", "1/s")
    r.kv("Co-60 atoms made per day", N * out["Co-59"]["rate"] * 86400, ".4e", "1/d")
    r.line()
    r.line("1 mg of dissolved Al-27 (short-lived product: it saturates)")
    Nal = m.n_atoms(1e-3, c.M_AL, c.NA)
    lam28 = c.lam_of("Al-28")
    r.kv("atoms of Al-27", Nal, ".4e")
    r.kv("Al-28 production", Nal * out["Al-27"]["rate"], ".4e", "1/s")
    r.kv("Al-28 saturation activity (production / 1)", Nal * out["Al-27"]["rate"], ".4e", "Bq")
    r.kv("mean life of Al-28", 1.0 / lam28, ".2f", "s")
    r.kv("pool transit time Q/V", c.V_REG / c.Q_LOOP, ".1f", "s")
    r.save(c.out("l_g_act"))
    return dict(eff=eff, out=out)


def balance():
    r = Report()
    r.line("Lesson g2: the activity balance of the pool, source = decay + removal")
    r.line("(bypass flow, efficiency and Chapter 55's classroom concentrations by name)")
    r.line()
    nucs = ("Co-60", "Mn-54", "Zn-65", "Na-24", "Mn-56", "Al-28")
    r.line(f"removal k = eta Q / V, register volume {c.V_REG:.0f} m3")
    k = k_rem(c.V_REG)
    r.kv("k", k, ".4e", "1/s")
    r.kv("1/k (mean residence before the bed)", 1.0 / k / 3600.0, ".2f", "h")
    r.line()
    r.line("nuclide   half-life     lambda 1/s    lambda/k   atoms taken by bed")
    rows = {}
    for n in nucs:
        T = data.half_life(n)
        lam = c.lam_of(n)
        frac = k / (lam + k)
        rows[n] = dict(T=T, lam=lam, frac=frac)
        if T < 3600:
            ts = f"{T / 60:8.2f} min"
        elif T < 86400 * 3:
            ts = f"{T / 3600:8.2f} h  "
        elif T < 86400 * 400:
            ts = f"{T / 86400:8.2f} d  "
        else:
            ts = f"{T / YEAR:8.2f} a  "
        r.line(f"{n:7s} {ts}  {lam:.4e}  {lam / k:9.4f}   {frac * 100:9.4f} %")
    r.line()
    r.line("steady state A = lam N, N = Ndot/(lam + k), per atom/s of source:")
    for n in nucs:
        lam = rows[n]["lam"]
        r.line(f"  {n:7s} {lam / (lam + k):.4e} Bq per (atom/s)")
    r.line()
    r.line("inverse: the source that Chapter 55's classroom concentrations demand")
    r.line("  (a classroom value of that chapter, NOT a measurement)")
    out = {}
    for n, c_b in CONC55.items():
        lam = c.lam_of(n)
        A = c_b * c.V_REG
        Ndot = A * (lam + k) / lam
        out[n] = dict(A=A, Ndot=Ndot, Rbq=A * k)
        r.line(f"  {n:6s} C {c_b:7.1f} Bq/m3  A {A:.3e} Bq  Ndot {Ndot:.3e} atoms/s")
    r.line()
    r.line("compare the bed rate with Chapter 55's R = C Q eta / 3600:")
    for n, c_b in CONC55.items():
        r.line(f"  {n:6s} R = {c_b * Q_P * ETA / 3600.0:.4f} Bq/s   (this chapter {out[n]['Rbq']:.4f})")
    r.line()
    r.line("which Co-59 / Zn-64 mass in the water would that source need?")
    f = m.core_fraction(c.Q_LOOP, T_CORE, c.V_REG)
    for n, tgt, M_ in (("Co-60", "Co-59", c.M_CO), ("Zn-65", "Zn-64", c.M_ZN)):
        s = c.capture_cm2(tgt)
        rate = m.activation_rate_per_atom(s, c.PHI_TH, f)
        N_tgt = out[n]["Ndot"] / rate
        mass_g = N_tgt / c.NA * M_
        ab = 1.0 if tgt == "Co-59" else data.abundance("Zn-64")
        mass_el = mass_g / ab
        rel_d = mass_el / (1.0 / k / 86400.0)
        out[n].update(mass_el_g=mass_el, rel_g_d=rel_d)
        r.line(f"  {n}: {tgt} atoms {N_tgt:.3e} -> element mass {mass_el:.4f} g in the pool;")
        r.line(f"       one-box release {rel_d:.4f} g/d of the element (abundance {ab:.4f})")
    co_g_d = out["Co-60"]["rel_g_d"]
    steel_g_d = co_g_d / c.ACT["Co_wt_frac_steel"]
    al = c.corrosion_budget()
    r.line()
    r.kv("steel that carries that Co at 0.1 wt %", steel_g_d, ".2f", "g/d")
    r.kv("aluminium the clad releases (lesson d3)", al["mass_d"], ".4f", "g/d")
    r.kv("ratio steel needed / aluminium released", steel_g_d / al["mass_d"], ".1f")
    r.line()
    r.line("clean-up of a long-lived species after the source stops (register V)")
    for n in ("Co-60", "Zn-65", "Na-24"):
        lam = rows[n]["lam"]
        r.line(f"  {n:6s} 10x: removal alone {math.log(10) / k / 3600:7.2f} h; "
               f"with decay {math.log(10) / (k + lam) / 3600:7.2f} h")
    r.save(c.out("l_g_balance"))
    return dict(rows=rows, out=out, k=k)


def source():
    """Lesson g4: from a concentration to the source it implies (the inverse question)."""
    r = Report()
    RHO_SS = float(data.entry("materials24.ss_composition")["value"]["rho"])
    r.line("Lesson g4: what source does a given water concentration imply? (A-991)")
    r.line("(Chapter 55's 1000 Bq/m3 of Co-60 is a classroom INPUT, tag c, not a result)")
    k = k_rem(c.V_REG)
    lam = c.lam_of("Co-60")
    f = m.core_fraction(c.Q_LOOP, T_CORE, c.V_REG)
    s59 = c.capture_cm2("Co-59")
    rate = m.activation_rate_per_atom(s59, c.PHI_TH, f)
    C = CONC55["Co-60"]
    A = C * c.V_REG
    Ndot = A * (lam + k) / lam
    N59 = Ndot / rate
    rel_atoms = N59 * k
    rel_g_d = rel_atoms / c.NA * c.M_CO * 86400.0
    al = c.corrosion_budget()
    r.line()
    r.line("step 1: the Co-60 the pool must make each second")
    r.kv("Co-60 concentration (Chapter 55, classroom)", C, ".1f", "Bq/m3")
    r.kv("pool activity A = C V", A, ".3e", "Bq")
    r.kv("removal k = eta Q / V", k, ".4e", "1/s")
    r.kv("production Ndot = A (lam + k)/lam", Ndot, ".4e", "atoms/s")
    r.line()
    r.line("step 2: the dissolved Co-59 that production needs (core fraction f)")
    r.kv("core fraction f = Q t_c / V", f, ".4e")
    r.kv("capture rate per dissolved atom r", rate, ".4e", "1/s")
    r.kv("Co-59 atoms in the water N = Ndot / r", N59, ".4e")
    r.kv("= Co mass in the pool", N59 / c.NA * c.M_CO, ".4f", "g")
    r.kv("Co-59 that must ENTER per second (N k)", rel_atoms, ".4e", "atoms/s")
    r.kv("= element mass per day", rel_g_d, ".4f", "g/d")
    r.line()
    r.line("step 3: which metal carries that cobalt?")
    r.kv("aluminium the clad releases at 0.1 uA/cm2 (lesson d3)", al["mass_d"], ".4f", "g/d")
    r.kv("cobalt fraction the released aluminium would need", rel_g_d / al["mass_d"], ".4f")
    steel = rel_g_d / c.ACT["Co_wt_frac_steel"]
    r.kv("steel at 0.1 wt % Co that must corrode", steel, ".2f", "g/d")
    r.kv("ratio steel needed / aluminium released (mass)", steel / al["mass_d"], ".1f")
    vol_ss = steel * 365.25 / RHO_SS
    vol_al = al["mass_d"] * 365.25 / c.RHO_AL
    r.kv("steel density (Chapter 24, tag b)", RHO_SS, ".2f", "g/cm3")
    r.kv("steel volume removed per year", vol_ss, ".1f", "cm3/a")
    r.kv("aluminium volume removed per year", vol_al, ".1f", "cm3/a")
    r.kv("ratio of volumes (not of masses)", vol_ss / vol_al, ".1f")
    r.line()
    r.line("area x penetration that steel would need: A = V / p")
    r.line("p um/a   area m2")
    for p in (0.01, 0.1, 1.0):
        r.line(f"{p:6.2f}   {vol_ss * 1e-6 / (p * 1e-6):10.0f}")
    r.kv("clad: area x penetration", al["A"] * al["pen_um_yr"], ".2f", "m2 um/a")
    r.kv("steel would need area x penetration", vol_ss, ".1f", "m2 um/a")
    r.line()
    r.line("step 4: the same chain run FORWARD (a consistency check, not a validation)")
    for g_d in (0.1, 1.0, steel):
        n_in = g_d * c.ACT["Co_wt_frac_steel"] / c.M_CO * c.NA / 86400.0
        n59 = n_in / k
        a_ss = n59 * rate * lam / (lam + k)
        r.line(f"steel {g_d:8.2f} g/d -> pool Co-60 concentration {a_ss / c.V_REG:9.3f} Bq/m3")
    r.line()
    r.line("step 4b: what the answer depends on (steel at 0.1 wt % Co)")
    for nm, V in c.VOLUMES:
        kV = k_rem(V)
        fV = m.core_fraction(c.Q_LOOP, T_CORE, V)
        rV = m.activation_rate_per_atom(s59, c.PHI_TH, fV)
        nin = C * V * kV * (lam + kV) / (lam * rV)
        r.line(f"  pool {nm:9s} {V:5.0f} m3 -> {nin / c.NA * c.M_CO * 86400.0 / c.ACT['Co_wt_frac_steel']:8.3f} g/d")
    alloy = data.entry("ch24.alloy_midpoints")["value"]["al6061"]
    r.kv("sum of the alloying elements, teaching Al-6061 (A-470)", sum(alloy.values()), ".3f", "wt %")
    r.line()
    r.line("step 5: the same cobalt activated INSIDE the steel, in the core flux")
    r_solid = s59 * c.PHI_TH
    r.kv("capture rate per atom in solid steel in the core (sigma phi)", r_solid, ".4e", "1/s")
    r.kv("ratio solid / dissolved = 1 / f", r_solid / rate, ".1f")
    N_solid = Ndot / r_solid
    m_co = N_solid / c.NA * c.M_CO
    r.kv("Co-59 standing in the flux for eps = 1", m_co * 1e3, ".3f", "mg")
    r.line("release fraction eps   steel mass standing in the core (0.1 wt % Co)")
    for eps in (1.0, 0.1, 0.01):
        r.line(f"{eps:8.2f}                {m_co / eps / c.ACT['Co_wt_frac_steel'] * 1e3:10.2f} mg")
    r.save(c.out("l_g_source"))
    return dict(rel_g_d=rel_g_d, steel=steel, ratio=steel / al["mass_d"], f=f)


def tritium():
    r = Report()
    r.line("Lesson g3: tritium made in the water itself, and who removes it (A-992)")
    xD = c.X_D
    n_H = 2.0 * 1.0 * c.NA / (2.0 * c.M_H + c.M_O)
    sig = c.xs_b("H-2", "sigma_a") * 1e-24 * c.west()
    r.kv("hydrogen atoms per cm3 of water (1 g/cm3)", n_H, ".4e")
    r.kv("deuterium atoms per hydrogen (A-992)", xD, ".3e")
    r.kv("D(n,gamma)T cross section (book data)", sig / 1e-24, ".6f", "b")
    lamT = c.lam_of("H-3")
    r.kv("tritium half-life", data.half_life("H-3") / YEAR, ".3f", "a")
    r.line()
    E = c.evaporation_m3_d(38.0)
    r.kv("evaporation at 38 C (Chapter 48 code)", E, ".4f", "m3/d")
    r.line()
    r.line("volume    phi_eff    Ndot 1/s    k_evap 1/s  lambda 1/s  A_ss   C_ss Bq/m3")
    res = {}
    for name, V in c.VOLUMES:
        f = m.core_fraction(c.Q_LOOP, T_CORE, V)
        phi = c.PHI_TH * f
        Nd = m.tritium_atoms_per_s(xD, n_H, sig, phi, V * 1e6)
        kE = E / 86400.0 / V
        A_ss = lamT * Nd / (lamT + kE)
        res[name] = dict(Nd=Nd, kE=kE, A_ss=A_ss, phi=phi)
        r.line(f"{name:9s} {phi:.2e} {Nd:.3e} {kE:.3e}  {lamT:.3e} {A_ss:.2e} {A_ss / V:.2e}")
    d = res["register"]
    r.line()
    r.line("register volume, first-year growth with and without the sink")
    r.kv("lambda t after one year", lamT * YEAR, ".5f")
    r.kv("activity after 1 year, no evaporation", d["Nd"] * (1 - math.exp(-lamT * YEAR)), ".3e", "Bq")
    r.kv("activity after 1 year with evaporation", lamT * d["Nd"] * (1 - math.exp(-(lamT + d["kE"]) * YEAR)) / (lamT + d["kE"]), ".3e", "Bq")
    r.kv("saturation without a sink (= Ndot)", d["Nd"], ".3e", "Bq")
    r.kv("saturation with evaporation as the sink", d["A_ss"], ".3e", "Bq")
    r.kv("sink / decay  k_evap / lambda", d["kE"] / lamT, ".3f")
    r.kv("time constant 1/(lambda + k_evap)", 1.0 / (lamT + d["kE"]) / YEAR, ".3f", "a")
    r.kv("share of tritium removed by the bed (resin)", 0.0, ".1f")
    r.line()
    r.line("adding a pool flux of the order of A-992 over the whole volume")
    Nd2 = m.tritium_atoms_per_s(xD, n_H, sig, c.POOL_FLUX, c.V_REG * 1e6)
    r.kv("extra production", Nd2, ".3e", "atoms/s")
    r.kv("total / loop-only production", (d["Nd"] + Nd2) / d["Nd"], ".3f")
    r.line()
    r.line("what leaves with the vapour (not a release estimate)")
    C_ss = d["A_ss"] / c.V_REG
    r.kv("water concentration", C_ss, ".3e", "Bq/m3")
    r.kv("tritium carried out per day", C_ss * E, ".3e", "Bq/d")
    r.save(c.out("l_g_tritium"))
    return dict(res=res, lamT=lamT, E=E)


if __name__ == "__main__":
    act()
    balance()
    source()
    tritium()
