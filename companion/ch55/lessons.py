"""The numbers of every lesson of Chapter 55, one report per lesson.  main() returns the unrounded
values, which checks, handover, gen_tables and gen_fig read."""
import math

import common as c
import model as m

D, H, YR = c.DAY, c.HOUR, c.YR
TF = c.T("F-18")
V = {}


def rep(title):
    r = c.Report()
    r.line(title)
    return r


def why():
    r = rep("c-why: atoms behind one gigabecquerel, and what a day does")
    for n in ("F-18", "Cu-64", "Co-58", "Ge-68", "Co-60"):
        T = c.T(n)
        r.line(f"{n:<6} T {T / D:>10.4g} d  atoms per GBq {1e9 / m.lam(T):.3e}  left 1 d {m.factor(T, D):.4g}"
               f"  1 a {m.factor(T, YR):.4g}")
    r.kv("atoms Co-60 / F-18", c.T("Co-60") / TF, ".0f")
    r.save(c.out("c_why"))


def conc():
    S = c.SOL
    r = rep("c-conc: one week of dry waste")
    A = c.WEEK_GBQ * 1e9 * c.STR["solid_waste_fraction"]
    mass = S["bag_volume_L"] * S["bags_per_week"] * S["bulk_density_loose_kg_L"]
    V.update(bin_A=A, bin_kg=mass, bin_C=A / mass / 1e3, bin_Co=A * c.STR["impurity_fraction"])
    r.kv("one batch on arrival (Chapter 32)", c.BATCH_GBQ, ".3f", "GBq")
    r.kv("F-18 a week", c.WEEK_GBQ, ".2f", "GBq")
    r.kv("in the bin", A / 1e9, ".4f", "GBq")
    r.kv("mass of the week", mass, ".2f", "kg")
    r.kv("per gram", V["bin_C"], ".5g", "Bq/g")
    r.kv("per litre", V["bin_C"] * S["bulk_density_loose_kg_L"] * 1e3, ".4g", "Bq/L")
    r.kv("Co-58 in the bin", V["bin_Co"], ".4g", "Bq")
    r.kv("Co-58 per gram", V["bin_Co"] / mass / 1e3, ".3g", "Bq/g")
    r.kv("Co-58 assumed per batch", V["bin_Co"] / c.STR["workdays_per_week"], ".4g", "Bq")
    r.kv("  over the 1.4 kBq of one cartridge (abstract)", V["bin_Co"] / c.STR["workdays_per_week"] / 1.4e3, ".2f")
    r.line("one syringe: 20 g with 100 MBq in a bag of 5 kg")
    r.kv("syringe alone", 100e6 / 20, ".3g", "Bq/g")
    r.kv("averaged over the bag", 100e6 / 5000, ".3g", "Bq/g")
    r.kv("syringe over bag: factor, half-lives", 250.0, ".0f", f"{math.log2(250):.2f}")
    r.kv("averaged over the week", 100e6 / mass / 1e3, ".4g", "Bq/g")
    r.save(c.out("c_conc"))


def law():
    r = rep("d-law: halvings from the bin to the invented level")
    C0 = V["bin_C"]
    n = math.log2(C0 / c.L1)
    V.update(bin_n=n, bin_h=n * TF / H)
    for k in range(0, 17, 2):
        r.line(f"  {k:>2} half-lives {k * TF / H:>6.2f} h  {C0 / 2 ** k:.5g} Bq/g")
    r.kv("after 15", C0 / 2 ** 15, ".4g", "Bq/g")
    r.kv("log2", n, ".4f")
    r.kv("time", n * TF / H, ".3f", "h")
    rows = []
    for nu in ("C-11", "F-18", "Cu-64", "I-131", "Co-58", "Co-57", "Ge-68", "Co-60"):
        T = c.T(nu)
        rows.append([nu, T / D, n * T / D, n * T / YR, math.log2(1.1) * T / D])
        V["law_d_" + nu] = n * T / D
    r.table(["nuclide", "T d", "time d", "time a", "10 % more, d"], rows, ["s", ".4g", ".4g", ".4g", ".3g"])
    r.kv("start 2 x: extra", TF / H, ".2f", "h")
    r.kv("start 1.1 x: extra half-lives", math.log2(1.1), ".4f")
    r.save(c.out("d_law"))


def rule():
    r = rep("d-rule: half-lives needed for a ratio, and what ten leave")
    rows = []
    for e in (1, 2, 3, 4, 6, 9):
        R = 10.0 ** e
        n = math.log2(R)
        rows.append([f"1e{e}", n, R / 1024.0, 100 * (10 / n - 1)])
    r.table(["ratio", "needed", "left after ten / level", "ten against needed %"], rows, ["s", ".2f", ".4g", "+.1f"])
    r.kv("half-lives per factor ten", math.log2(10), ".4f")
    r.kv("F-18: hours per factor ten", math.log2(10) * TF / H, ".3f", "h")
    short = math.log2(1e4) - 10
    r.kv("ratio 1e4: short by, half-lives", short, ".2f")
    for nu, s, u in (("F-18", H, "h"), ("Mo-99", D, "d"), ("Co-60", YR, "a")):
        r.kv(f"  {nu}", short * c.T(nu) / s, ".1f", u)
    r.save(c.out("d_rule"))


def mix():
    X = c.MIX
    conc0 = {"F-18": X["F18_Bq_g"], "Co-58": X["Co58_Bq_g"], "Co-57": X["Co57_Bq_g"]}
    lim = {k: c.L1 for k in conc0}
    Ts = {k: c.T(k) for k in conc0}
    r = rep("d-mix: a bag with two traces")
    tF = m.time_to_level(TF, conc0["F-18"], c.L1)
    t = m.mix_time(conc0, lim, Ts)
    rows = []
    for nm, x in (("0", 0.0), ("F-18 alone", tF), ("2 d", 2 * D), ("20 d", 20 * D), ("mixture", t), ("90 d", 90 * D)):
        v = {k: conc0[k] * m.factor(Ts[k], x) for k in conc0}
        rows.append([nm, x / D, v["F-18"], v["Co-58"], v["Co-57"], sum(v.values())])
    r.table(["when", "d", "F-18", "Co-58", "Co-57", "sum"], rows, ["s", ".4g", ".4g", ".4g", ".4g", ".4g"])
    r.kv("F-18 alone", tF / H, ".3f", "h")
    r.kv("mixture", t / D, ".3f", "d")
    r.kv("ratio", t / tF, ".1f")
    r.line("trial by hand, the two cobalts only")
    for d_ in (30, 50, 40, 45):
        a, b = conc0["Co-58"] * m.factor(Ts["Co-58"], d_ * D), conc0["Co-57"] * m.factor(Ts["Co-57"], d_ * D)
        r.line(f"  day {d_}: {a:.3f} + {b:.3f} = {a + b:.3f}")
    r.kv("one factor of ten: Co-58, d", m.decade_time(Ts["Co-58"]) / D, ".1f", f"over F-18: {Ts['Co-58'] / TF:.0f}")
    V.update(mix_h=tF / H, mix_d=t / D)
    one = conc0["F-18"]
    r.line("share of Co-58 (activity, start) against the time, F-18 at 1e4 Bq/g")
    rows = []
    V["share"] = []
    for e in range(-28, -7):
        q = 10 ** (e / 4)
        tt = m.mix_time({"F-18": one, "Co-58": one * q}, lim, Ts)
        V["share"].append((q, tt / D))
        if e % 4 == 0:
            rows.append([f"1e{e // 4}", one * q, tt / D])
    r.table(["share", "Co-58 Bq/g", "time d"], rows, ["s", ".3g", ".4g"])
    lims = {"F-18": c.LEVELS["F-18"], "Co-58": c.LEVELS["Co-58"], "Co-57": c.LEVELS["Co-57"]}
    r.kv("sum of fractions at 0 with table levels", m.sum_of_fractions(conc0, lims, Ts, 0), ".4g")
    n = len(conc0)
    lo = max(m.time_to_level(Ts[k], conc0[k], lim[k]) for k in conc0)
    hi = max(m.time_to_level(Ts[k], n * conc0[k], lim[k]) for k in conc0)
    r.kv("lower bound", lo / D, ".3f", "d")
    r.kv("upper bound", hi / D, ".3f", "d")
    r.save(c.out("d_mix"))


def fill():
    r = rep("e-fill: one week in the tank")
    A = c.WEEK_GBQ * 1e9 * c.STR["drain_fraction"]
    Tf, vol = c.LIQ["fill_days"] * D, c.LIQ["inflow_L_per_week"]
    S = A / Tf
    ceil = S / m.lam(TF)
    Au = m.tank_activity_filling(S, TF, Tf)
    day = A / c.STR["workdays_per_week"]
    Ab = m.tank_with_batches(day, TF, [i * D for i in range(5)], Tf)
    Ab5 = m.tank_with_batches(day, TF, [i * D for i in range(5)], 4 * D)
    V.update(tank_A=A, tank_S=S, tank_ceil=ceil, tank_Au=Au)
    r.kv("F-18 to the drain in a week", A / 1e6, ".1f", "MBq")
    r.kv("steady inflow S", S, ".1f", "Bq/s")
    r.kv("inflow in one half-life", S * TF / 1e6, ".3f", "MBq")
    r.kv("ceiling S/lambda", ceil / 1e6, ".3f", "MBq")
    r.kv("mean life 1/lambda", 1 / m.lam(TF) / H, ".3f", "h")
    r.kv("lambda T_fill", m.lam(TF) * Tf, ".1f")
    for n in (1, 2, 3, 4, 7):
        r.kv(f"after {n} half-lives", ceil * (1 - 0.5 ** n) / 1e6, ".3f", "MBq")
    r.kv("share of the week still there", Au / A, ".4f")
    rows = []
    for nm, a in (("steady", Au), ("five batches, closed at day 7", Ab), ("just after the fifth batch", Ab5), ("all at the last moment", A)):
        C = a / vol
        h = m.time_to_level(TF, C, c.LL) / H
        rows.append([nm, a / 1e6, C, max(0.0, math.log2(C / c.LL)), h])
        V["hold_" + nm.split()[0] + ("5" if "fifth" in nm else "")] = h
    r.table(["arrival", "MBq", "Bq/L", "half-lives", "hold h"], rows, ["s", ".4g", ".4g", ".3f", ".2f"])
    r.kv("Ge-68: 1 - e^-x over x, one week", m.tank_activity_filling(1, c.T("Ge-68"), Tf) / Tf, ".4f")
    r.line("one curve: share still there, (1 - e^-x) / x with x = lambda t")
    for x in (0.1, 1.0, 5.0, m.lam(TF) * Tf):
        r.kv(f"  x = {x:.3g}", m.build_up_share(x), ".3f")
    r.kv("five equal batches: shorter by", math.log2(5) * TF / H, ".1f", "h")
    r.save(c.out("e_fill"))


def tanks():
    r = rep("e-tank: how many tanks")
    Tf = c.LIQ["fill_days"]
    for h in (17.5 / 24, 7.0, 7.5, 10.0, 21.0):
        r.kv(f"hold {h:.3g} d, fill {Tf:g} d", m.n_tanks(h * D, Tf * D), "d", "tanks")
    p = V["hold_all"]
    r.kv("planned stay after closing", c.LIQ["hold_days_each"] * 24, ".0f", "h")
    r.kv("largest hold needed", p, ".2f", "h")
    r.kv("planned / needed", c.LIQ["hold_days_each"] * 24 / p, ".1f")
    for k in (10, 100, 1000):
        r.kv(f"{k} x the activity: hold", p + math.log2(k) * TF / H, ".1f", "h")
    r.kv("half-lives in the planned stay", 7 * D / TF, ".1f")
    CI = 7 * D / math.log2(V["tank_A"] / c.LIQ["inflow_L_per_week"] / c.LL) / D
    r.kv("half-life for which the largest hold is 7 d", CI, ".3f", "d")
    r.save(c.out("e_tank"))


def seg():
    r = rep("e-seg: a little long-lived water, and a few cartridges")
    X, vol = c.SEG, c.LIQ["inflow_L_per_week"]
    TG = c.T("Ge-68")
    A = X["rinse_L"] * X["rinse_Ge68_Bq_L"]
    r.kv("Ge-68 in the rinse", A / 1e6, ".2f", "MBq")
    r.kv("poured into the tank", A / (vol + X["rinse_L"]), ".4g", "Bq/L")
    r.kv("weekly for 50 weeks", A * 50 / 1e6, ".1f", "MBq")
    t = m.time_to_level(TG, X["rinse_Ge68_Bq_L"], c.LL)
    r.kv("kept apart: to the invented level", t / D, ".0f", "d")
    r.kv("kept apart: to the invented level", t / YR, ".2f", "a")
    r.kv("activity then in the bottle", A * m.factor(TG, t), ".4g", "Bq")
    kg, Co = X["cartridge_mass_kg"], V["bin_Co"]
    rest = V["bin_kg"] - kg
    r.kv("Co-58 over the whole week", Co / V["bin_kg"] / 1e3, ".3f", "Bq/g")
    C = Co / kg / 1e3
    r.kv("Co-58 in the bag of cartridges", C, ".3f", "Bq/g")
    r.kv("cartridges: half-lives, days", math.log2(C / c.L1), ".3f", f"{m.time_to_level(c.T('Co-58'), C, c.L1) / D:.0f} d")
    r.kv("mass without cartridges", rest, ".1f", "kg")
    r.kv("kg d apart (cartridges)", kg * m.time_to_level(c.T("Co-58"), C, c.L1) / D, ".0f")
    r.save(c.out("e_seg"))


def solid():
    S = c.SOL
    r = rep("f-solid: drums, density and dose rate")
    g = (S["bags_per_week"], S["bag_volume_L"])
    e = (S["drum_volume_L"], S["drum_fill_fraction"], S["working_weeks_per_year"])
    V.update(drums_loose=m.drums_per_year(*g, 1.0, *e), drums_comp=m.drums_per_year(*g, S["vrf_compaction"], *e))
    r.kv("loose volume a week", g[0] * g[1], ".0f", "L")
    r.kv("loose volume a year", g[0] * g[1] * e[2] / 1e3, ".1f", "m3")
    r.kv("drums a year, loose", V["drums_loose"], ".1f")
    r.kv("drums a year, compacted", V["drums_comp"], ".1f")
    r.kv("mass a year", V["bin_kg"] * e[2], ".0f", "kg")
    rho = S["bulk_density_loose_kg_L"]
    rows = []
    for v in (1, 4):
        use = e[0] * e[1]
        kg = use * rho * v
        A = kg * 1e3 * V["bin_C"]
        k1 = c.GAMMA_F18 * A / 1e6
        rows.append([v, kg, V["bin_C"], V["bin_C"] * rho * v * 1e3, A / 1e9, k1])
        V[f"drum_A{v}"], V[f"drum_k{v}"], V[f"drum_kg{v}"] = A, k1, kg
    r.table(["VRF", "kg", "Bq/g", "Bq/L", "GBq", "uGy/h at 1 m"], rows, [".0f", ".1f", ".4g", ".4g", ".4g", ".4g"])
    for v in (1, 2, 3, 4, 8):
        r.kv(f"drums a year, VRF {v}", m.drums_per_year(*g, float(v), *e), ".1f")
    r.kv("density 0.05 for 0.08: concentration, time", rho / 0.05, ".2f", f"{math.log2(rho / 0.05) * TF / H:.2f} h")
    r.kv("log2 4 half-lives of F-18", 2 * TF / H, ".2f", "h")
    r.kv("compacted drum after 27.1 h", V["drum_k4"] * m.factor(TF, 27.1 * H), ".2g", "uGy/h")
    r.kv("sixty-two compacted against 247 loose", V["drums_comp"] * V["drum_A4"] / (V["drums_loose"] * V["drum_A1"]), ".4f")
    r.line()
    r.line("Drum against a point on its axis: R 0.29 m, filled height 0.64 m, mid-height")
    R = c.DRUM["radius_m"]
    Ht = e[0] * e[1] / 1e3 / (math.pi * R ** 2)
    r.kv("filled height", Ht, ".3f", "m")
    nd = c.data.nuclear()
    wt, air = nd["qc_ch30"]["photon_tables"], nd["air32"]
    mr = math.exp(m._loglog(0.511, wt["energy_MeV"], wt["water_mu_rho"]))
    V["mu_rho"] = mr
    r.kv("mu/rho of water at 511 keV", mr, ".4f", "cm2/g")
    mu1 = mr * 100 * rho
    rows = []
    for d in (0.34, 0.39, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
        q0 = m.cylinder_over_point(R, Ht, d, 0.0, 40)
        q1 = m.cylinder_over_point(R, Ht, d, mu1, 40)
        q4 = m.cylinder_over_point(R, Ht, d, 4 * mu1, 40)
        rows.append([d, d - R, q0, q1, q4])
        V[f"geo_{d:g}"] = (q0, q1, q4)
    r.table(["from axis m", "from wall m", "no absorption", "loose", "compacted"], rows, [".2f", ".2f", ".3f", ".3f", ".3f"])
    r.line("last two columns: uncollided photons only, so too low by the scattered ones")
    r.line()
    r.line("The same with Compton-scattered photons, own Monte Carlo (value and standard error)")
    rows, res = [], {}
    for v in (1, 4):
        res[v] = m.drum_photons(R, Ht, rho * v, (0.39, 0.5, 1.0, 3.0), wt["energy_MeV"], wt["water_mu_rho"], air["E_MeV"],
                                air["mu_en_rho_cm2_g"], nd["data_ch23"]["photon"]["z_over_a"]["water"], c.DRUM["histories"], c.DRUM["seed"])
    for d in (0.39, 0.5, 1.0, 3.0):
        a, b = res[1][d], res[4][d]
        rows.append([d, a[0], a[2], a[3], b[0], b[2], b[3], 4 * b[2] / a[2]])
        V[f"mc_{d:g}"] = [a, b]
    r.table(["axis m", "loose unc", "loose all", "se", "press unc", "press all", "se", "ratio"], rows,
            [".2f", ".3f", ".3f", ".4f", ".3f", ".3f", ".4f", ".2f"])
    r.kv("histories each", c.DRUM["histories"], "d")
    r.save(c.out("f_solid"))


def clear():
    X = c.PILE
    r = rep("g-clear: a level from a scenario and a dose")
    crit = c.PATH["dose_criterion_uSv_a"]
    r.kv("criterion", crit, ".0f", "uSv in a year")
    nd = c.data.nuclear()
    air = nd["air32"]
    E, mu = list(air["E_MeV"]), list(air["mu_en_rho_cm2_g"])
    rows = []
    for nu in ("F-18", "Co-58", "Co-57", "Co-60"):
        G = c.gamma_k(nu)
        T = c.T(nu)
        heff = m.tank_activity_filling(1.0, T, X["hours"] * H) / H
        dose = G * X["mass_kg"] * 1e3 / 1e6 / X["distance_m"] ** 2 * heff
        V["level_" + nu] = crit / dose
        assert abs(crit / dose / c.scenario_level(nu) - 1) < 1e-12
        rows.append([nu, G, heff, dose, crit / dose, c.LEVELS[nu]])
    r.table(["nuclide", "Gamma", "eff. hours", "uSv/a per Bq/g", "level Bq/g", "GSR Part 3"], rows,
            ["s", ".4f", ".4g", ".4g", ".3g", ".3g"])
    r.kv("other scenario: level", crit / c.PATH["dose_per_Bq_g_uSv_a"], ".2f", "Bq/g")
    r.kv("one day of decay, F-18: factor", 2 ** (D / TF), ".0f")
    for nu in ("F-18", "Co-58", "Co-60"):
        r.kv(f"effective hours of 100 and 1000, {nu}", m.tank_activity_filling(1.0, c.T(nu), 100 * H) / H, ".1f",
             f"{m.tank_activity_filling(1.0, c.T(nu), 1000 * H) / H:.1f}")
    r.kv("mean life of Co-58", 1 / m.lam(c.T("Co-58")) / H, ".0f", "h")
    r.line("one tonne of this chapter's waste as a ball, no absorption")
    for rho in (c.SOL["bulk_density_loose_kg_L"], c.SOL["bulk_density_loose_kg_L"] * c.SOL["vrf_compaction"]):
        vol = X["mass_kg"] / rho / 1e3
        R = (3 * vol / (4 * math.pi)) ** (1 / 3)
        q1, q2 = m.sphere_over_point_1m(R, 1.0), m.sphere_over_point_1m(R, R + 1.0)
        r.line(f"  {rho:.2f} kg/L: {vol:.2f} m3, radius {R:.2f} m; 1 m from the centre {q1:.2f} of the point value, 1 m from the surface {q2:.3f};"
               f" Co-60 level there {V['level_Co-60'] / q2:.2f} Bq/g")
    r.save(c.out("g_clear"))
    r = rep("g-turn: the scenario turned round")
    for mass in (100, 1000, 10000):
        r.kv(f"{mass} kg: level for Co-60", V["level_Co-60"] * 1000 / mass, ".3g", "Bq/g")
    for h in (10, 100, 1000):
        r.kv(f"{h} h: level for Co-60", V["level_Co-60"] * 100 / h, ".3g", "Bq/g")
    r.kv("dose at 1 Bq/g of Co-60, base scenario", crit / V["level_Co-60"], ".1f", "uSv")
    r.kv("two nuclides, 0.10 Co-60 and 0.40 Co-58", crit * (0.10 / V["level_Co-60"] + 0.40 / V["level_Co-58"]), ".2f", "uSv")
    r.save(c.out("g_turn"))


def meas():
    M = c.MEAS
    r = rep("g-meas: below the level, with an uncertain reading")
    u = math.hypot(M["rel_unc_1sd"], M["geometry_rel"])
    f = 1 + M["k_decision"] * u
    V.update(meas_u=u, meas_f=f, meas_max=c.L1 / f, meas_hl=math.log2(f))
    r.kv("u", u, ".4f")
    r.kv("1 + k u", f, ".4f")
    r.kv("largest reading", c.L1 / f, ".4f", "Bq/g")
    r.kv("extra half-lives", math.log2(f), ".4f")
    for n, unit, s in (("F-18", "min", 60.0), ("Co-58", "d", D), ("Ge-68", "d", D), ("Co-60", "d", D)):
        r.kv(f"extra wait {n}", math.log2(f) * c.T(n) / s, ".1f", unit)
    for x in (0.25, 0.50, 0.80, 0.95):
        r.kv(f"reading {x:.2f}: upper", x * f, ".3f", "Bq/g")
    r.kv("reading 0.80: extra half-lives", math.log2(0.8 * f), ".3f")
    u4 = math.hypot(M["rel_unc_1sd"] / 2, M["geometry_rel"])
    r.kv("four counts: u", u4, ".4f")
    r.kv("four counts: 1 + k u", 1 + M["k_decision"] * u4, ".4f")
    r.kv("floor of many counts", 1 + M["k_decision"] * M["geometry_rel"], ".4f")
    r.kv("largest reading over the level, upper", 0.8 * f, ".3f", f"extra F-18 {math.log2(0.8 * f) * TF / 60:.1f} min, Co-60 {math.log2(0.8 * f) * c.T('Co-60') / D:.0f} d")
    r.kv("two errors with one common cause: u", M["rel_unc_1sd"] + M["geometry_rel"], ".2f")
    r.save(c.out("g_meas"))


def sens():
    import numpy as np
    U = c.UNC
    s, n, R = U["a0_rel_1sd"], U["mc_samples"], 1e6
    r = rep("g-sens: twenty per cent in the start, C0/L = 1e6")
    V["sens_rel"] = s / math.log(R)
    r.kv("sigma_t in half-lives", s / math.log(2), ".4f")
    r.kv("relative spread of the time", V["sens_rel"], ".5f")
    r.kv("ln(C0/L)", math.log(R), ".4f")
    for nu in ("F-18", "Co-58", "Ge-68"):
        T = c.T(nu)
        r.kv(f"{nu}: time, sigma_t", T * math.log2(R) / D, ".5g", f"{T * s / math.log(2) / D:.4g} d")
    x = TF
    a = R * np.exp(np.random.default_rng(U["mc_seed"]).normal(0, s, n))
    t = x * np.log2(a)
    sd = float(np.std(t, ddof=1))
    V["mc"] = (sd / H, x * s / math.log(2) / H, sd / math.sqrt(2 * (n - 1)) / H, n)
    r.kv("sampled sigma_t, F-18", sd / H, ".4f", "h")
    r.kv("formula", V["mc"][1], ".4f", "h")
    r.kv("standard error, samples", V["mc"][2], ".4f", f"h, n = {n}")
    h = c.data.nuc("Ge-68")["half_life"]
    rel = float(h["unc"]) / float(h["value"])
    r.kv("Ge-68 half-life, relative uncertainty", rel, ".2e")
    r.kv("Ge-68: time change from it", rel * c.T("Ge-68") * math.log2(R) / D, ".2f", "d")
    r.save(c.out("g_sens"))


def streams():
    r = rep("c-streams: where one batch of F-18 goes")
    B, y = c.BATCH_GBQ, c.Y_FDG
    dec = 1 - m.factor(TF, c.T_SYN * 60)
    left = 1 - y - dec
    V.update(syn_dec=dec, syn_left=left)
    r.kv("on arrival", B, ".2f", "GBq")
    r.kv("product", y * B, ".2f", "GBq")
    r.kv("decayed in 30 min: share", dec, ".4f", f"{dec * B:.2f} GBq")
    r.kv("left in the module: share", left, ".4f", f"{left * B:.2f} GBq")
    r.kv("bin per batch", c.STR["solid_waste_fraction"] * B, ".3f", "GBq")
    r.kv("module / bin", left / c.STR["solid_waste_fraction"], ".1f")
    r.kv("module after 15 h", left * B * m.factor(TF, 15 * H) * 1e3, ".1f", "MBq")
    for yy in (0.55, 0.65):
        r.kv(f"product share {yy}: left share", 1 - yy - dec, ".3f")
    d45 = 1 - m.factor(TF, 45 * 60)
    r.kv("45 min: decayed, left, left changes by", d45, ".3f", f"{1 - y - d45:.3f}, {100 * ((1 - y - d45) / left - 1):.0f} %")
    r.kv("largest product share possible in 30 min", 1 - dec, ".3f")
    r.kv("Ga-68 in 30 min", 1 - m.factor(c.T("Ga-68"), 1800), ".3f")
    rest = left - c.STR["solid_waste_fraction"] - c.STR["drain_fraction"]
    r.kv("left without bin and drain: share", rest, ".3f", f"{rest * B:.2f} GBq")
    r.save(c.out("c_streams"))


def gen():
    r = rep("f-gen: a Ge-68 generator at the end of its life")
    TG, TA = c.T("Ge-68"), c.T("Ga-68")
    mon = YR / 12
    G = c.GEN
    A = c.GE68_A_CAL * 1e9
    f = m.factor(TG, G["calibration_to_disposal_months"] * mon)
    C = A * f / (G["body_mass_kg"] * 1e3)
    t = m.time_to_level(TG, C, c.L1)
    V.update(gen_A=A * f, gen_a=t / YR, gen_n=t / TG)
    r.kv("left after 18 months", f, ".4f")
    r.kv("activity", A * f / 1e6, ".1f", "MBq")
    r.kv("per gram", C, ".4g", "Bq/g")
    r.kv("half-lives to the level", t / TG, ".2f")
    r.kv("years to the level", t / YR, ".2f", "a")
    r.kv("years to one thousandth of the start", TG * math.log2(1000) / YR, ".2f", "a")
    r.kv("activity then, one thousandth of 1.85 GBq", A / 1e3 / 1e6, ".2f", "MBq")
    r.kv("that per gram of 2 kg", A / 1e3 / (G["body_mass_kg"] * 1e3), ".0f", "Bq/g")
    r.kv("retired at 12 months: years", m.time_to_level(TG, A * m.factor(TG, 12 * mon) / 2e3, c.L1) / YR, ".2f", "a")
    r.kv("Ga/Ge at equilibrium", m.lam(TA) / (m.lam(TA) - m.lam(TG)), ".6f")
    for h in (1, 2, 4, 8):
        r.kv(f"Ga/Ge after {h} h", m.daughter_ratio(TG, TA, h * H), ".3f")
    r.kv("time to 99 %", math.log(100) / (m.lam(TA) - m.lam(TG)) / H, ".2f", "h")
    r.kv("kerma at 1 m from Ga-68", c.k(c.H32, "gammaK.Ga-68") * A * f / 1e6, ".1f", "uGy/h")
    r.kv("daughter counted again with the same level", t / TG + 1, ".1f", f"half-lives, {(t + TG) / YR:.1f} a")
    r.kv("Tc-99m/Mo-99 if every decay fed it", c.T("Mo-99") / (c.T("Mo-99") - c.T("Tc-99m")), ".3f")
    r.save(c.out("f_gen"))


def target():
    r = rep("f-target: the window foil after a year of beam (Chapter 29)")
    A8 = c.k(c.H29, "activation.Havar.Co58_after_year") * 1e6
    A7 = c.k(c.H29, "activation.Havar.Co57_after_year") * 1e6
    foil = None
    for g, v in c.data.register().items():
        if isinstance(v, dict):
            for kk, e in v.items():
                if isinstance(e, dict) and e.get("ledger") == "A-561" and isinstance(e.get("value"), dict) and "foil_um" in e["value"]:
                    foil = e["value"]["foil_um"]
    dens = 8.3
    kg = math.pi / 4 * (c.FOIL["foil_diameter_mm"] / 10) ** 2 * foil * 1e-4 * dens
    conc0 = {"Co-58": A8 / kg, "Co-57": A7 / kg}
    lim = {k: c.L1 for k in conc0}
    Ts = {k: c.T(k) for k in conc0}
    t = m.mix_time(conc0, lim, Ts)
    V.update(foil_g=kg, foil_a=t / YR, foil_A8=A8, foil_A7=A7)
    r.kv("foil thickness, density", foil, ".0f", f"um, {dens} g/cm3")
    r.kv("mass", kg, ".3f", "g")
    for k in conc0:
        r.kv(f"{k}", conc0[k], ".3g", f"Bq/g, alone {m.time_to_level(Ts[k], conc0[k], c.L1) / YR:.2f} a,"
             f" {m.time_to_level(Ts[k], conc0[k], c.L1) / Ts[k]:.1f} T")
    r.kv("mixture", t / YR, ".2f", "a")
    cross = math.log(A8 / A7) / (m.lam(Ts["Co-58"]) - m.lam(Ts["Co-57"]))
    r.kv("Co-57 passes Co-58 after", cross / D, ".0f", "d")
    r.kv("mass x 2 or activity x 0.5: change", Ts["Co-57"] / D, ".0f", "d")
    r.kv("mass x 10: change", Ts["Co-57"] * math.log2(10) / YR, ".2f", "a")
    r.kv("total after a year of rest", (A8 * m.factor(Ts["Co-58"], YR) + A7 * m.factor(Ts["Co-57"], YR)) / 1e6, ".1f", "MBq")
    r.kv("log2(A8/A7), 1/T8 - 1/T7 per day", math.log2(A8 / A7), ".3f", f"{D / Ts['Co-58'] - D / Ts['Co-57']:.5f}")
    s30 = (A8 * m.factor(Ts["Co-58"], 30 * D) + A7 * m.factor(Ts["Co-57"], 30 * D)) / (A8 + A7)
    r.kv("total activity left after 30 d", s30, ".3f")
    r.kv("2 Bq of Co-60 in the foil alone", m.time_to_level(c.T("Co-60"), 2 / kg, c.L1) / YR, ".1f", "a")
    r.line("one foil a year, ten foils")
    V["foil_one"] = {}
    for nu, A in (("Co-58", A8), ("Co-57", A7)):
        T = Ts[nu]
        hi, lo = m.single_arrivals(A, T, YR, 10), m.single_arrivals(A, T, YR, 10, YR)
        mean = m.mean_after_arrival(A, T, YR, 10)
        five = m.single_arrivals(A, T, YR, 10, 5 * YR)
        V["foil_one"][nu] = {"hi": hi, "lo": lo, "mean": mean, "five": five}
        r.kv(f"{nu}: just after the tenth, mean, a year later", hi / 1e6, ".1f", f"{mean / 1e6:.1f}, {lo / 1e6:.1f} MBq; five years after {five / 1e6:.2f}")
    r.kv("Co-57 per gram of ten foils, five years after", V["foil_one"]["Co-57"]["five"] / (10 * kg), ".3g", "Bq/g")
    r.save(c.out("f_target"))


def resin():
    R = c.RES
    r = rep("f-resin: one bed, two loads")
    cap = R["bed_volume_L"] * R["capacity_eq_per_L"] * R["replace_at_fraction_capacity"]
    t1 = cap / R["ionic_load_eq_per_d"]
    t2 = c.k(c.H50, "resin.anion_front_time_middle_load")
    load = c.k(c.H50, "load.total_middle")
    r.kv("equivalents used of the bed", cap, ".1f", "eq")
    r.kv("load, low assumption", R["ionic_load_eq_per_d"], ".3f", "eq/d")
    r.kv("load, Chapter 50 middle", load, ".3f", "eq/d")
    rows = []
    for nm, t in (("a", t1), ("b", t2)):
        A = {k: m.stock(v * R["bypass_flow_m3_h"] * R["removal_eff"] / H, c.T(k), t * D) for k, v in R["c_pool_Bq_m3"].items()}
        tot = sum(A.values())
        n = 365.25 / t
        kg = R["bed_volume_L"] * 0.7
        rows.append([t, n, n * R["bed_volume_L"], tot / 1e6, A["Co-60"] / 1e6, n * tot / 1e6, A["Co-60"] / kg / 1e3])
        V["resin_" + nm] = {"t": t, "A": A, "tot": tot, "n": n, "year": n * tot}
        r.line(f"load {nm}: " + ", ".join(f"{k} {v / 1e6:.2f}" for k, v in A.items()) + " MBq")
    r.table(["days", "beds/a", "L/a", "MBq/bed", "Co-60", "MBq/a", "Co-60 Bq/g"], rows, [".0f", ".2f", ".1f", ".3g", ".3g", ".4g", ".4g"])
    r.kv("activity a year, b over a", V["resin_b"]["year"] / V["resin_a"]["year"], ".3f")
    r.kv("volume a year, b over a", t1 / t2, ".2f")
    t3 = cap / load
    A3 = {k: m.stock(v * R["bypass_flow_m3_h"] * R["removal_eff"] / H, c.T(k), t3 * D) for k, v in R["c_pool_Bq_m3"].items()}
    y3 = 365.25 / t3 * sum(A3.values())
    V["resin_c"] = {"t": t3, "n": 365.25 / t3, "tot": sum(A3.values()), "year": y3}
    r.kv("Chapter 50 load, this chapter's rule: days", t3, ".0f", f"{365.25 / t3 * R['bed_volume_L']:.0f} L/a, {y3 / 1e6:.0f} MBq/a, {100 * (y3 / V['resin_a']['year'] - 1):+.0f} %")
    r.kv("  from the load, from the rule", t1 / t3, ".2f", f"{t3 / t2:.2f}")
    kk = {k: c.gamma_k(k) * v / 1e6 for k, v in V["resin_a"]["A"].items()}
    r.line("bare at 1 m, uGy/h: " + ", ".join(f"{k} {v:.1f}" for k, v in kk.items()) + f"; sum {sum(kk.values()):.1f}; without Co-60 {100 * (1 - kk['Co-60'] / sum(kk.values())):.0f} %")
    cap_a = sum(v for v in R["c_pool_Bq_m3"].values()) * R["bypass_flow_m3_h"] * R["removal_eff"] * 8766 / 1e6
    r.kv("captured in a year, no decay", cap_a, ".1f", "MBq/a")
    r.kv("Co-60 at 14 kg to the level", m.time_to_level(c.T("Co-60"), V["resin_a"]["A"]["Co-60"] / 14e3, c.L1) / YR, ".0f", "a")
    r.save(c.out("f_resin"))


def fuel():
    r = rep("f-fuel: a rack that fills, if the reactor is built")
    N, cap = c.ELEMENTS_A, c.POOL["rack_capacity_elements"]
    V.update(fuel_y=cap / N)
    r.kv("elements a year (Chapter 14)", N, ".2f")
    for q in (200, cap, 400):
        r.kv(f"rack of {q}: years", q / N, ".1f", "a")
    for f in (0.8, 1.2):
        r.kv(f"{f} x the elements: years", cap / (N * f), ".1f", "a")
    r.kv("after ten years (Chapter 22)", c.RACK_N, ".0f", "elements")
    r.kv("total decay heat then (Chapter 22)", c.RACK_KW, ".2f", "kW")
    ages = [1 / 365.25, 7 / 365.25, 30 / 365.25, 100 / 365.25, 1.0, 10.0]
    W = [c.heat(a) for a in ("1 d", "1 week", "30 d", "100 d", "1 a", "10 a")]
    full, young = N * m.powerlaw_integral(ages, W), N * m.powerlaw_integral(ages[:5], W[:5])
    r.line("six points of Chapter 22, W: " + ", ".join(f"{x:.4g}" for x in W))
    r.kv("power law between them, one day to ten years", full / 1e3, ".2f", f"kW, {100 * young / full:.0f} % from the first year, {100 * (full / 1e3 / c.RACK_KW - 1):+.0f} % against Chapter 22")
    P1 = c.k(c.H32, "spent.photon_power_per_element.cooling_1_a")
    r.kv("one element after a year: total, photons", 56.0, ".1f", f"W, {P1:.2f} W")
    vol = c.data.reg("ch22.pool")["volume_m3"]
    r.kv("pool water", vol, ".0f", "m3")
    r.kv("warming if nothing took the heat", c.RACK_KW * 1e3 * D / (vol * 993 * 4179), ".2f", "K/d")
    r.save(c.out("f_fuel"))


def classes():
    r = rep("c-classes: the bin crosses a class line by waiting")
    r.kv("half-lives under 100 d", ", ".join(n for n in ("F-18", "Cu-64", "I-131", "Co-58", "Co-57", "Ge-68", "Co-60") if c.T(n) < 100 * D))
    r.kv("factor in 3 a, T = 100 d", 2 ** (3 * YR / (100 * D)), ".0f")
    r.kv("factor in 3 a, Co-57", 2 ** (3 * YR / c.T("Co-57")), ".1f")
    r.kv("factor in 300 a, Cs-137", 2 ** (300 * YR / c.T("Cs-137")), ".0f")
    for nu, s, u in (("F-18", H, "h"), ("Co-60", YR, "a")):
        r.kv(f"border of concentration x 10: {nu}", math.log2(10) * c.T(nu) / s, ".1f", u)
    r.save(c.out("c_classes"))


def budget():
    r = rep("h-budget: the store after ten years")
    y = c.LONG["years"] * YR
    S = {}
    wk = c.SOL["working_weeks_per_year"]
    S["bin F-18"] = ("F-18", wk * V["bin_A"])
    S["bin Co-58"] = ("Co-58", wk * V["bin_Co"])
    S["generators"] = ("Ge-68", c.GEN["n_generators_in_use"] * 12 / c.GEN["calibration_to_disposal_months"] * V["gen_A"])
    S["foil Co-58"] = ("Co-58", c.FOIL["foils_per_year"] * V["foil_A8"])
    S["foil Co-57"] = ("Co-57", c.FOIL["foils_per_year"] * V["foil_A7"])
    for k_ in ("Co-60", "Mn-54", "Zn-65"):
        S["resin " + k_] = (k_, V["resin_a"]["n"] * V["resin_a"]["A"][k_])
    rows = []
    V["bud"] = {}
    for nm, (nu, s) in S.items():
        A = m.stock(s / YR, c.T(nu), y)
        V["bud"][nm] = {"S": s, "A": A, "tau": c.T(nu) / math.log(2) / YR, "ceil": s / YR / m.lam(c.T(nu))}
        rows.append([nm, s / 1e6, V["bud"][nm]["tau"], V["bud"][nm]["ceil"] / 1e6, A / 1e6])
    r.table(["stream", "in MBq/a", "mean life a", "ceiling MBq", "after 10 a MBq"], rows, ["s", ".4g", ".4g", ".4g", ".4g"])
    grp = {}
    for nm, v in V["bud"].items():
        g = nm.split()[0]
        grp.setdefault(g, [0.0, 0.0])
        grp[g][0] += v["S"]
        grp[g][1] += v["A"]
    now = sum(v[1] for g, v in grp.items() if g != "resin")
    tot = now + grp["resin"][1]
    V.update(bud_grp=grp, bud_now=now, bud_tot=tot)
    for g, v in grp.items():
        r.kv(f"{g}: in a year, in the store", v[0] / 1e6, ".4g", f"MBq/a, {v[1] / 1e6:.4g} MBq, {100 * v[1] / tot:.1f} %")
    r.kv("without the reactor", now / 1e6, ".0f", "MBq")
    r.kv("with the resin", tot / 1e6, ".0f", "MBq")
    r.kv("generators' share without the reactor", grp["generators"][1] / now, ".3f")
    r.kv("Ga-68 beside its mother adds", grp["generators"][1] / 1e6, ".0f", "MBq")
    r.kv("inflow F-18 / generators", S["bin F-18"][1] / S["generators"][1], ".0f")
    r.kv("stock generators / F-18", grp["generators"][1] / V["bud"]["bin F-18"]["A"], ".1f")
    r.line()
    r.line("Generators and foils come one at a time: MBq just after an arrival, mean of the gap, just before the next")
    nG = c.GEN["n_generators_in_use"] * 12 / c.GEN["calibration_to_disposal_months"]
    gap = YR / nG
    TG = c.T("Ge-68")
    n10 = int(c.LONG["years"] * YR / gap + 1e-9)
    G1 = {"hi": m.single_arrivals(V["gen_A"], TG, gap, n10), "lo": m.single_arrivals(V["gen_A"], TG, gap, n10, gap),
          "mean": m.mean_after_arrival(V["gen_A"], TG, gap, n10)}
    F1 = {q: V["foil_one"]["Co-58"][q] + V["foil_one"]["Co-57"][q] for q in ("hi", "lo", "mean")}
    b0 = grp["bin"][1]
    V["one"] = {"gen": G1, "foil": F1, "hi": G1["hi"] + F1["hi"] + b0, "lo": G1["lo"] + F1["lo"] + b0, "gap_months": gap / YR * 12}
    r.kv("months between generators", gap / YR * 12, ".1f", f"{n10} in ten years")
    for nm, q in (("generators", G1), ("foils", F1)):
        r.kv(nm, q["hi"] / 1e6, ".0f", f"{q['mean'] / 1e6:.0f}, {q['lo'] / 1e6:.0f}")
    r.kv("campus, both just arrived", V["one"]["hi"] / 1e6, ".0f", f"MBq; both just before the next {V['one']['lo'] / 1e6:.0f}")
    S12 = c.GEN["n_generators_in_use"] * c.GE68_A_CAL * 1e9 * m.factor(TG, YR)
    r.kv("generators retired after 12 months: a year, mean stock", S12 / 1e6, ".0f", f"{m.stock(S12 / YR, TG, y) / 1e6:.0f} MBq")
    r.line("bare point at 1 m, uGy/h")
    r.kv("  generators (Ga-68), F-18 of the bin, a week's fresh bags", c.gamma_k("Ga-68") * grp["generators"][1] / 1e6, ".0f",
         f"{c.GAMMA_F18 * V['bud']['bin F-18']['A'] / 1e6:.1f}, {c.GAMMA_F18 * V['bin_A'] / 1e6:.0f}")
    dw = V["drums_comp"] / wk
    r.kv("pressed drums a working week", dw, ".3f", f"{c.STORE['free_drum_places']} places last {c.STORE['free_drum_places'] / dw:.0f} weeks")
    r.kv("x of the resin's Co-60 in one bed", m.lam(c.T("Co-60")) * V["resin_a"]["t"] * D, ".3f", f"share {m.build_up_share(m.lam(c.T('Co-60')) * V['resin_a']['t'] * D):.3f}")
    r.line("resin inflow MBq/a and stock: " + ", ".join(f"{k_} {S['resin ' + k_][1] / 1e6:.0f}, {V['bud']['resin ' + k_]['A'] / 1e6:.0f}" for k_ in ("Co-60", "Mn-54", "Zn-65")))
    st = V["resin_b"]
    r.kv("resin, Chapter 50 load: after ten years", sum(m.stock(st["n"] * a / YR, c.T(k_), y) for k_, a in st["A"].items()) / 1e6, ".0f", "MBq")
    r.kv("Co-60 after 10 a / ceiling", V["bud"]["resin Co-60"]["A"] / V["bud"]["resin Co-60"]["ceil"], ".3f")
    r.save(c.out("h_budget"))


def extra():
    """Second numbers of the lessons: other cases, other questions, same models."""
    r = rep("Second numbers used in the lessons")
    one = c.BATCH_GBQ * 1e9 * c.STR["solid_waste_fraction"] / V["bin_kg"] / 1e3
    r.kv("bin, last batch only", one, ".0f", "Bq/g")
    r.kv("  half-lives, hours", math.log2(one), ".2f", f"{math.log2(one) * TF / H:.1f} h")
    chain = sum(one * m.factor(TF, i * D) for i in range(5))
    r.kv("  all five, each with its own decay", chain, ".1f", "Bq/g")
    r.kv("Co-60 left after 10 a", m.factor(c.T("Co-60"), 10 * YR), ".3f")
    TM = c.T("Mo-99")
    R = 300e6 / 1500                      # 300 MBq in 1.5 kg: 2e5 Bq/g
    r.kv("Mo-99: T, ratio, needed, ten", TM / D, ".3f", f"d, {R:.3g}, {math.log2(R) * TM / D:.1f} d, {10 * TM / D:.1f} d")
    mod = V["syn_left"] * c.BATCH_GBQ * 1e9
    C = mod / c.LIQ["inflow_L_per_week"]
    r.kv("module rinsed into the tank: Bq/L", C, ".3g", f"hold {math.log2(C / c.LL) * TF / H:.1f} h")
    r.kv("tank at 1 m, all at the end", c.GAMMA_F18 * V["tank_A"] / 1e6, ".1f", "uGy/h")
    r.kv("tank at 1 m, steady", c.GAMMA_F18 * V["tank_Au"] / 1e6, ".2f", "uGy/h")
    r.kv("tank after 17.5 h, at 1 m", c.GAMMA_F18 * V["tank_A"] / 1e6 * m.factor(TF, 17.5 * H), ".3f", "uGy/h")
    r.kv("volume at which 0.2 MBq gives 1000 Bq/L", 0.2e6 / c.LL, ".0f", "L")
    r.kv("litre days: bottle, tank", c.SEG["rinse_L"] * 1800, ".0f", f"{502 * 1800:.3g}")
    r.kv("ten minutes at 1 m from the loose drum", V["drum_k1"] / 6, ".1f", "uGy")
    r.kv("ten minutes at 0.5 m", V["drum_k1"] / 6 * 4, ".1f", "uGy")
    G = {k: c.k(c.H32, "gammaK." + k) for k in ("Co-60", "Mn-54", "Zn-65") if "gammaK." + k in c.H32}
    b = V["resin_a"]["A"]
    r.kv("resin bed at 1 m, Co-60", G["Co-60"] * b["Co-60"] / 1e6, ".1f", "uGy/h")
    r.kv("t90 = 2.30 mean lives: Ge-68, Co-60", math.log(10) / m.lam(c.T("Ge-68")) / YR, ".2f", f"a, {math.log(10) / m.lam(c.T('Co-60')) / YR:.1f} a")
    h = c.data.nuc("Ge-68")["half_life"]
    r.kv("Ge-68 half-life, value and uncertainty", float(h["value"]), ".2f", f"{float(h['unc']):.2f} d")
    X = c.MIX
    for t in (V["mix_d"],):
        r.kv("mixture at its time: Co-58, Co-57", X["Co58_Bq_g"] * m.factor(c.T("Co-58"), t * D), ".3f", f"{X['Co57_Bq_g'] * m.factor(c.T('Co-57'), t * D):.3f}")
    r.kv("store without generators", (V["bud_now"] - V["bud_grp"]["generators"][1]) / 1e6, ".0f", "MBq")
    r.kv("Co-57 of the foil in the store", V["bud"]["foil Co-57"]["A"] / 1e6, ".0f", "MBq")
    r.kv("foil Co-58 in the store", V["bud"]["foil Co-58"]["A"] / 1e6, ".0f", "MBq")
    for nm in ("generators", "foil Co-57"):
        r.kv(f"{nm}: closed store", V["bud"][nm]["A"] / 1e6 * m.factor(c.T("Ge-68" if nm == "generators" else "Co-57"), 5 * YR), ".2f", "MBq after 5 a")
    r.save(c.out("extra"))


def main():
    for f in (why, conc, law, rule, mix, fill, tanks, seg, solid, clear, meas, sens, streams, gen, target, resin, fuel, classes, budget, extra):
        f()
    return V


if __name__ == "__main__":
    main()
