"""Lessons d (released energy, pool heat-up, storage): l_energy, l_pool,
l_storage. Decay power from the chapter's groups (dh_groups.txt) plus the
U-239/Np-239 chain; history = one Ch 14 cycle unless stated."""
import math

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

lam, a_h, _ = c.groups()
Q = c.q_fission_MeV()
P0 = c.P_NOM
cyc = c.cycle()
T1 = cyc["fpd"] * 86400.0
net = c.network()
iu, inp = net.index("U-239"), net.index("Np-239")
R = c.u238_capture_per_fission()


def ratio(t, segments=None):
    """Decay power / P0 (fission products by groups + U-239 + Np-239)."""
    seg = segments or [(T1, 1.0)]
    fp = m.exp_history(t, seg, a_h, lam, Q)
    T = sum(d for d, _ in seg)
    # actinides with the equivalent constant-power duration (they saturate
    # within days; only the last cycle matters)
    p1, p2 = m.u239_np239_power(t, min(T, seg[-1][0]), R, net.lam[iu],
                                net.lam[inp], net.e_tot[iu], net.e_tot[inp], Q)
    return fp + (p1 + p2) * seg[-1][1]


def energy(t_end, segments=None, n=600):
    """Released decay energy from shutdown to t_end (J), log-grid trapezoid
    plus the first 1 ms at the shutdown value."""
    s = np.concatenate(([0.0], np.logspace(-3, math.log10(t_end), n)))
    return float(np.trapezoid(ratio(s, segments), s)) * P0


# ------------------------------------------------------------- l_energy
r = Report()
r.line(f"Decay energy released after the Ch 14 cycle ({cyc['fpd']:.2f} FPD, "
       f"{P0/1e6:.0f} MW)")
r.line("(fission products by the 34 groups + U-239 + Np-239)")
rows = []
for lab, t in [("10 s", 10.0), ("1 min", 60.0), ("10 min", 600.0), ("1 h", 3600.0),
               ("1 d", 86400.0), ("1 week", 604800.0), ("30 d", 2.592e6)]:
    E = energy(t)
    ww = float(m.way_wigner_energy(t, T1)) * P0
    rows.append([lab, float(ratio([t])[0]), E / 1e6, ww / 1e6, E / (P0 * t)])
r.table(["t", "P/P0", "E MJ", "E WW MJ", "mean P/P0"], rows,
        ["", ".5f", ".2f", ".2f", ".5f"])
r.line()
r.line("hand check of the Way-Wigner energy at 1 h:")
t = 3600.0
r.kv("  t^0.8, (t+T)^0.8, T^0.8", f"{t**0.8:.1f}, {(t+T1)**0.8:.1f}, {T1**0.8:.1f}")
r.kv("  1.25 x 0.0622 x P0 x bracket", 1.25 * 0.0622 * P0 * (t ** 0.8 - (t + T1) ** 0.8 + T1 ** 0.8) / 1e6, ".2f", "MJ")
r.line("size of the finite-operation correction relative to t^0.8,")
r.line("0.8 (t/T)^0.2 (Way-Wigner, t << T limit):")
r.line("  " + ", ".join(f"{lab} {0.8 * (t / T1) ** 0.2:.3f}" for lab, t in
                        [("10 s", 10.0), ("1 min", 60.0), ("1 h", 3600.0),
                         ("1 d", 86400.0), ("1 week", 604800.0)]))
r.save(c.out("l_energy"))

# --------------------------------------------------------------- l_pool
pool = c.ch22("pool")
V = float(pool["volume_m3"])
T0 = float(pool["T0_C"])
rho = c.water(T0, "rho")
cp = c.water(T0, "cp")
M = rho * V
r = Report()
r.line("Adiabatic pool heat-up (no losses; teaching pool)")
r.kv("pool water", V, ".0f", "m3")
r.kv("  mass M = rho V", M / 1e3, ".1f", "t")
r.kv("  heat capacity M cp", M * cp / 1e6, ".1f", "MJ/K")
rows = []
for lab, t in [("0 s", 0.0), ("1 min", 60.0), ("1 h", 3600.0), ("10 h", 36000.0),
               ("1 d", 86400.0), ("1 week", 604800.0)]:
    P = float(ratio([t])[0]) * P0
    rows.append([lab, P / 1e3, P / (M * cp) * 3600.0])
r.table(["t", "P kW", "dT/dt K/h"], rows, ["", ".1f", ".3f"])
r.save(c.out("l_pool_a"))
r = Report()
r.line("Pool temperature with no heat removal at all (adiabatic)")
rows = []
for lab, t in [("1 h", 3600.0), ("10 h", 36000.0), ("1 d", 86400.0),
               ("3 d", 259200.0), ("1 week", 604800.0)]:
    rows.append([lab, energy(t) / 1e6, T0 + energy(t) / (M * cp)])
r.table(["t", "E MJ", "T C"], rows, ["", ".1f", ".2f"])
for dT in (10.0, 30.0, 62.0):
    tt = m.time_to_temperature(dT, M, cp, lambda s: energy(s, n=300), 3.0e7)
    r.kv(f"time for +{dT:.0f} K (adiabatic)", tt / 3600.0, ".2f", "h")
r.line("doubling the time multiplies the RISE by (summation; Way-Wigner):")
for lab, t in [("1 h -> 2 h", 3600.0), ("12 h -> 24 h", 43200.0),
               ("1 d -> 2 d", 86400.0), ("3.5 d -> 7 d", 302400.0)]:
    r.kv(f"  {lab}", f"{energy(2 * t) / energy(t):.3f}; "
         f"{m.way_wigner_energy(2 * t, T1) / m.way_wigner_energy(t, T1):.3f}")
r.kv("  pure t^0.8 law, 2^0.8", 2 ** 0.8, ".3f")
sat = data.reg("water22.nist_saturation")
hfg = float(np.interp(100.0, sat["T_C"], np.array(sat["h_v"]) - np.array(sat["h_l"]))) * 1e3
r.save(c.out("l_pool_b"))
r = Report()
r.kv("latent heat at about 100 C (NIST)", hfg / 1e3, ".1f", "kJ/kg")
for lab, t in [("1 d", 86400.0), ("1 week", 604800.0)]:
    P = float(ratio([t])[0]) * P0
    r.kv(f"evaporation if all of P boils, {lab}", P / hfg * 3600.0, ".1f", "kg/h")
UA = float(pool["UA_kW_K"]) * 1e3
r.kv("illustrative loss coefficient UA (teaching value)", UA / 1e3, ".1f", "kW/K")
r.kv("  pool time constant M cp / UA", M * cp / UA / 3600.0, ".0f", "h")
for lab, t in [("1 d", 86400.0), ("1 week", 604800.0)]:
    P = float(ratio([t])[0]) * P0
    r.kv(f"  quasi-equilibrium rise P/UA, {lab}", P / UA, ".1f", "K")
r.save(c.out("l_pool_c"))
tt = np.concatenate(([0.0], np.logspace(1, math.log10(6.048e5), 80)))
Ecum = np.array([energy(x, n=200) if x > 0 else 0.0 for x in tt])
write_csv(c.csv("pool"), ["t_h", "T_C", "dTdt_Kph"],
          [[x / 3600.0, T0 + e / (M * cp), float(ratio([x])[0]) * P0 / (M * cp) * 3600]
           for x, e in zip(tt, Ecum)])

# ------------------------------------------------------------ l_storage
st = c.ch22("storage")
n_core = int(data.reg("hrr_safety13.plates_total"))
plates_std = int(data.reg("hrr.plates_standard"))
share = plates_std / n_core
ncyc = int(st["cycles_in_core"])
seg = c.cycle_segments(ncyc, frac=share)
r = Report()
r.line("Decay heat in pool storage")
r.kv("plates of a standard element / core", f"{plates_std} / {n_core}")
r.kv("mean power share of one element", share, ".4f")
r.kv("  mean element power", share * P0 / 1e3, ".1f", "kW")
r.kv("cycles in the core (teaching)", ncyc)
rows = []
for lab, t in [("1 d", 86400.0), ("1 week", 604800.0), ("30 d", 2.592e6),
               ("100 d", 8.64e6), ("1 a", 3.1536e7), ("10 a", 3.1536e8)]:
    rows.append([lab, float(ratio([t], seg)[0]) * P0, float(ratio([t], seg[-1:])[0]) * P0])
r.table(["after discharge", "element W", "last cycle only W"], rows,
        ["", ".1f", ".1f"])
r.save(c.out("l_storage_a"))
r = Report()
el_a = c.ch14_value("physical elements per year", "we5_elements.txt")[0]
yrs = c.ch14_value("storage time (teaching)", "we5_elements.txt")[0]
# elements discharged uniformly over yrs years: sum of single-element curves
n_el = int(round(el_a * yrs))
ages = (np.arange(n_el) + 0.5) / el_a * 3.1536e7
tot = float(np.sum(ratio(ages, seg))) * P0
r.kv("elements per year (Ch 14 WE 14-5)", el_a, ".2f")
r.kv("storage time (Ch 14 WE 14-5)", yrs, ".0f", "a")
r.kv("elements in the rack after it", n_el)
r.kv("total rack decay power (uniform ages)", tot / 1e3, ".2f", "kW")
r.kv("  youngest element's share", float(ratio(ages[:1], seg)[0]) * P0 / tot, ".3f")
r.save(c.out("l_storage_b"))
r = Report()
r.line("Irradiated targets (teaching activities; P = A x E per decay)")
tde = data.nuclear()["target_decay_energy"]
rows = []
for nuc, A_TBq, E_lp, E_em, T in [
        ("Lu-177", st["lu177_TBq"], tde["Lu-177"]["E_lp_keV"], tde["Lu-177"]["E_em_keV"], tde["Lu-177"]["T_s"]),
        ("I-131", st["i131_TBq"], net.e_lp[net.index("I-131")] * 1e3,
         net.e_em[net.index("I-131")] * 1e3, math.log(2) / net.lam[net.index("I-131")])]:
    E = (E_lp + E_em) * 1e3 * 1.602176634e-19             # J per decay
    A = A_TBq * 1e12
    rows.append([nuc, A_TBq, (E_lp + E_em), A * E, A * E * math.exp(-math.log(2) * 7 * 86400 / T)])
r.table(["target", "A TBq", "keV/decay", "P W at EOB", "P W at 7 d"], rows,
        ["", ".1f", ".1f", ".3f", ".3f"])
kw = float(st["mo_target_fission_kW"]) * 1e3
days = float(st["mo_target_days"])
sg = [(days * 86400.0, kw / P0)]
r.line(f"fission target: {kw/1e3:.0f} kW of fission for {days:.0f} d (teaching)")
for lab, t in [("1 h", 3600.0), ("1 d", 86400.0), ("1 week", 604800.0)]:
    r.kv(f"  decay power at {lab}", float(ratio([t], sg)[0]) * P0, ".1f", "W")
r.save(c.out("l_storage_c"))
