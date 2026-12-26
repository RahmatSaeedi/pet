r"""Lesson programs of Chapter 54: one expected/l_<key>.txt per lesson that
prints output, plus expected/values.json (unrounded values read by the
hand-over, the tables and the exercises).  Run from the project root:
    python -X utf8 companion/ch54/lessons.py
Every number is the book's own arithmetic on classroom inputs (tag c).
Raw strings only (D-964)."""
import json
import math
import os

import common as c
import model as m
import zone
from homayoun.report import Report, write_csv

V = {}
R = {}


def rep(key):
    R[key] = Report()
    return R[key]


MIN = 60.0
ALPHAS = [("slow", c.GROW["alpha_slow"]), ("medium", c.GROW["alpha_medium"]),
          ("fast", c.GROW["alpha_fast"]),
          ("ultrafast", c.GROW["alpha_ultrafast"])]

# ------------------------------------------------------------- c_grow
r = rep("c_grow")
r.line("t-squared growth: Q = alpha t^2  (alpha in kW/s^2)")
rows = []
for name, a in ALPHAS:
    rows.append([name, a, m.t_to_q(a, 100.0), m.t_to_q(a, 1000.0),
                 m.q_t2(a, 60.0), m.q_t2(a, 120.0)])
    V[f"grow.t1MW.{name}"] = m.t_to_q(a, 1000.0)
    V[f"grow.t100kW.{name}"] = m.t_to_q(a, 100.0)
r.table(["class", "alpha", "t100kW s", "t1MW s", "Q60 kW", "Q120 kW"], rows,
        ["s", ".4g", ".4g", ".4g", ".4g", ".4g"])
r.line()
r.kv("fast: ratio t1MW / t100kW", m.t_to_q(c.ALPHA, 1000.0) /
     m.t_to_q(c.ALPHA, 100.0), ".4f")
r.kv("sqrt(10)", math.sqrt(10.0), ".4f")
r.kv("fast: doubling of t", m.q_t2(c.ALPHA, 120.0) / m.q_t2(c.ALPHA, 60.0),
     ".4f")
r.kv("alpha ratio fast / medium", c.GROW["alpha_fast"] /
     c.GROW["alpha_medium"], ".4f")
r.kv("time ratio medium / fast to 1 MW", m.t_to_q(c.GROW["alpha_medium"],
     1000.0) / m.t_to_q(c.GROW["alpha_fast"], 1000.0), ".4f")

# ------------------------------------------------------------- d_load
r = rep("d_load")
r.line("Fire load of the three classroom compartments (A-1061, A-1062)")
rows = []
for key, area in (("rph", c.ROOM["rph_area_m2"]),
                  ("flt", c.ROOM["flt_area_m2"]),
                  ("cab", c.ROOM["cab_area_m2"])):
    inv = c.ROOM[key + "_kg"]
    q = m.fire_load_mj(inv, c.MAT)
    rows.append([key, sum(inv.values()), q, area, q / area])
    V[f"load.{key}.MJ"] = q
    V[f"load.{key}.density"] = q / area
r.table(["room", "mass kg", "load MJ", "area m2", "q MJ/m2"], rows,
        ["s", ".1f", ".1f", ".1f", ".2f"])
r.line()
inv = c.ROOM["rph_kg"]
for k, mass in inv.items():
    r.kv(f"rph {k}: m H", mass * c.MAT[k], ".1f", "MJ")
r.kv("rph density, wood doubled", m.fire_load_density(
    {**inv, "wood": 2 * inv["wood"]}, c.MAT, c.ROOM["rph_area_m2"]), ".2f",
    "MJ/m2")
r.kv("rph load in kWh", V["load.rph.MJ"] / 3.6, ".1f")
r.kv("wood-equivalent mass", V["load.rph.MJ"] / c.MAT["wood"], ".1f", "kg")
r.kv("wood-equivalent per m2", V["load.rph.MJ"] / c.MAT["wood"] /
     c.ROOM["rph_area_m2"], ".3f", "kg/m2")
V["load.rph.woodeq_kg"] = V["load.rph.MJ"] / c.MAT["wood"]

# ------------------------------------------------------------- d_vent
r = rep("d_vent")
r.line("Opening flow and ventilation-limited burning (A-1063)")
zn = m.neutral_ratio(c.OPEN["T_amb_K"], c.OPEN["T_gas_K"])
r.kv("neutral plane height / H", zn, ".4f")
r.kv("coefficient k in m_in = k W H^1.5", c.K_IN, ".4f", "kg/s/m^2.5")
W, H = c.ROOM["rph_door_w_m"], c.ROOM["rph_door_h_m"]
min_ = c.K_IN * W * H ** 1.5
r.kv("door W H^1.5", W * H ** 1.5, ".4f", "m^2.5")
r.kv("air inflow", min_, ".4f", "kg/s")
q_vc = m.vc_hrr_kw(c.K_IN, W, H, c.OPEN["E_air_MJ_per_kg"])
r.kv("ventilation-limited Q", q_vc, ".1f", "kW")
t_burn = m.burn_time_s(V["load.rph.MJ"], q_vc)
r.kv("burn-out time of the load", t_burn / MIN, ".2f", "min")
V.update({"vent.zn": zn, "vent.k": c.K_IN, "vent.W": W, "vent.air": min_,
          "vent.q_kw": q_vc, "vent.burn_min": t_burn / MIN})
r.line()
r.line("sensitivity to the gas temperature (one thing varies)")
rows = []
for tg in (700.0, 900.0, 1100.0):
    k = m.inflow_coeff(c.OPEN["Cd"], c.OPEN["T_amb_K"], tg, c.RHO_A, c.G_N)
    rows.append([tg, m.neutral_ratio(c.OPEN["T_amb_K"], tg), k])
r.table(["T gas K", "zn/H", "k"], rows, [".0f", ".4f", ".4f"])
r.line()
for wmul in (0.5, 1.0, 2.0):
    q = m.vc_hrr_kw(c.K_IN, W * wmul, H, c.OPEN["E_air_MJ_per_kg"])
    r.kv(f"door width x{wmul}: Q", q, ".1f", "kW")
V["vent.q_half_w"] = m.vc_hrr_kw(c.K_IN, W * 0.5, H, c.OPEN["E_air_MJ_per_kg"])
V["vent.q_1p2h"] = m.vc_hrr_kw(c.K_IN, W, H * 1.2, c.OPEN["E_air_MJ_per_kg"])

# ------------------------------------------------------------- d_rad
r = rep("d_rad")
r.line("What the fire load of each room is made of (shares of its total)")
for key in ("rph", "flt", "cab"):
    inv = c.ROOM[key + "_kg"]
    tot = V[f"load.{key}.MJ"]
    parts = ", ".join(f"{k} {100 * mass * c.MAT[k] / tot:.1f}%"
                      for k, mass in inv.items())
    r.line(f"{key}: {parts}")
r.line()
inv = c.ROOM["flt_kg"]
q_no = m.fire_load_mj({"polyethylene": inv["polyethylene"]}, c.MAT)
r.kv("flt without the charcoal", q_no, ".1f", "MJ")
r.kv("flt charcoal share", 1 - q_no / V["load.flt.MJ"], ".4f")
r.kv("flt charcoal if the bed is half", m.fire_load_mj(
    {"charcoal": 200.0, "polyethylene": 40.0}, c.MAT) / c.ROOM["flt_area_m2"],
    ".2f", "MJ/m2")
r.kv("flt density / rph density", V["load.flt.density"] /
     V["load.rph.density"], ".3f")
r.kv("cab density / rph density", V["load.cab.density"] /
     V["load.rph.density"], ".3f")
V["rad.charcoal_share"] = 1 - q_no / V["load.flt.MJ"]
V["rad.ratio_flt_rph"] = V["load.flt.density"] / V["load.rph.density"]
V["rad.ratio_cab_rph"] = V["load.cab.density"] / V["load.rph.density"]
r.line()
r.line("Dry waste kept in the room (Chapter 55 register, A-1083)")
SW = c.data.reg("waste.solid_streams")
mass_wk = (SW["bag_volume_L"] * SW["bags_per_week"]
           * SW["bulk_density_loose_kg_L"])
h_mix = 0.5 * (c.MAT["paper"] + c.MAT["polyethylene"])
r.kv("bag mass per week", mass_wk, ".1f", "kg")
r.kv("mean heat of paper and polyethylene", h_mix, ".1f", "MJ/kg")
r.kv("fire load added per week", mass_wk * h_mix, ".1f", "MJ")
r.kv("four weeks of waste", 4 * mass_wk * h_mix, ".1f", "MJ")
r.kv("four weeks / room load", 4 * mass_wk * h_mix / V["load.rph.MJ"], ".4f")
r.kv("density added by four weeks", 4 * mass_wk * h_mix /
     c.ROOM["rph_area_m2"], ".2f", "MJ/m2")
r.kv("room density with four weeks", (V["load.rph.MJ"] + 4 * mass_wk * h_mix)
     / c.ROOM["rph_area_m2"], ".2f", "MJ/m2")
V.update({"rad.waste_wk_kg": mass_wk, "rad.waste_wk_MJ": mass_wk * h_mix,
          "rad.waste_4wk_MJ": 4 * mass_wk * h_mix,
          "rad.waste_4wk_ratio": 4 * mass_wk * h_mix / V["load.rph.MJ"],
          "rad.waste_4wk_density": (V["load.rph.MJ"] + 4 * mass_wk * h_mix)
          / c.ROOM["rph_area_m2"]})

# ------------------------------------------------------------- e_cond
r = rep("e_cond")
a = c.ALPHA_WALL
r.kv("diffusivity alpha = k/(rho c)", a, ".4g", "m2/s")
r.line("penetration depth sqrt(alpha t) and the time L^2/alpha")
rows = []
for tm in (10.0, 30.0, 60.0, 120.0):
    rows.append([tm, math.sqrt(a * tm * MIN) * 100.0])
r.table(["t min", "sqrt(alpha t) cm"], rows, [".0f", ".2f"])
L = c.WALL["thickness_m"]
r.kv("L^2/alpha for L = 0.20 m", L * L / a / 3600.0, ".2f", "h")
r.kv("L^2/alpha for L = 0.10 m", 0.1 ** 2 / a / 3600.0, ".2f", "h")
r.line()
ts, t0, tt = 800.0, 20.0, 3600.0
for x in (0.02, 0.05, 0.10):
    ex = m.erfc_temp(x, tt, a, t0, ts)
    nu = m.slab_const_face(a, 0.6, x, tt, t0, ts)
    r.kv(f"x = {x:.2f} m, 1 h: erfc", ex, ".3f", "C")
    r.kv(f"x = {x:.2f} m, 1 h: finite diff", nu, ".3f", "C")
    V[f"cond.erfc.{x:.2f}"], V[f"cond.fd.{x:.2f}"] = ex, nu
V["cond.alpha"] = a
V["cond.L2a_h"] = L * L / a / 3600.0
r.line()
r.line("complementary error function")
V["cond.erfc_tab"] = [[e_, math.erfc(e_)] for e_ in (0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0)]
r.table(["eta", "erfc"], V["cond.erfc_tab"], [".2f", ".3f"])
r.line()
r.line("depth 0.20 m, face held at 800 C, wall treated as semi-infinite")
for lab, frac in (("1 % of the step", 0.01), ("140 K of the 780 K step", 140.0 / 780.0)):
    lo, hi = 0.0, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if math.erfc(mid) > frac else (lo, mid)
    eta = 0.5 * (lo + hi)
    tmin = (L / (2.0 * eta)) ** 2 / a / MIN
    r.kv(f"eta where erfc = {lab}", eta, ".4f")
    r.kv(f"time at 0.20 m for {lab}", tmin, ".1f", "min")
    V[f"cond.t_semi.{frac:.4f}"] = tmin

# ------------------------------------------------------------- e_rate
r = rep("e_rate")
r.line("Classroom furnace curve T0 + 345 log10(8 t + 1)  (A-1064)")
rows = [[tm, m.furnace_c(tm * MIN, c.WALL["T0_C"], c.WALL["curve_coef_K"])]
        for tm in (5, 15, 30, 60, 120, 180)]
r.table(["t min", "T gas C"], rows, [".0f", ".1f"])
r.line()
r.line("time for the back face to rise by the criterion (A-1064)")
rows = []
for th in (0.10, 0.15, 0.20, 0.30):
    hit, _ = m.slab_back_rise(c.ALPHA_WALL, th, 8 * 3600.0, c.WALL["T0_C"],
                              c.WALL["curve_coef_K"],
                              crit=c.WALL["crit_rise_K"], n=30)
    rows.append([th, hit / MIN, th * th / c.ALPHA_WALL / MIN])
    V[f"rate.hit.{th:.2f}"] = hit / MIN
r.table(["L m", "t_hit min", "L2/alpha min"], rows, [".2f", ".1f", ".1f"])
r.line()
r.kv("hit(0.20)/hit(0.10)", V["rate.hit.0.20"] / V["rate.hit.0.10"], ".3f")
r.kv("hit(0.30)/hit(0.15)", V["rate.hit.0.30"] / V["rate.hit.0.15"], ".3f")
r.kv("a pure L^2 law would give", 4.0, ".3f")
r.line()
r.line("one input at a time, L = 0.20 m")
rows = []
for lab, cr, cf_ in (("criterion 100 K", 100.0, 345.0),
                     ("criterion 140 K", 140.0, 345.0),
                     ("criterion 180 K", 180.0, 345.0),
                     ("curve 300", 140.0, 300.0),
                     ("curve 390", 140.0, 390.0)):
    hit, _ = m.slab_back_rise(c.ALPHA_WALL, 0.20, 8 * 3600.0,
                              c.WALL["T0_C"], cf_, crit=cr, n=30)
    rows.append([lab, hit / MIN])
    V[f"rate.sens.{lab}"] = hit / MIN
r.table(["case", "t_hit min"], rows, ["s", ".1f"])
r.kv("burn time of the load (d_vent)", V["vent.burn_min"], ".2f", "min")
r.kv("insulation time / burn time", V["rate.hit.0.20"] / V["vent.burn_min"], ".2f")

# ------------------------------------------------------------- e_weak
r = rep("e_weak")
E = c.ELEM
names, mins, popen = E["names"], E["minutes"], E["p_open"]
r.line("A series barrier: the weakest rated time and the demand hold")
r.table(["element", "rated min", "p not closed"],
        [[n, t, p] for n, t, p in zip(names, mins, popen)],
        ["s", ".0f", ".3f"])
r.line()
r.kv("composite time = min", min(mins), ".0f", "min")
hold = m.series_hold(popen)
r.kv("probability that all elements hold", hold, ".5f")
r.kv("wall alone", 1.0, ".5f")
r.kv("1 - hold", 1.0 - hold, ".5f")
r.kv("sum of the p (rare-event bound)", sum(popen), ".5f")
r.kv("hold if the door is kept shut (p=0)",
     m.series_hold([0.0 if n == "door" else p for n, p in zip(names, popen)]),
     ".5f")
r.kv("hold if the door doubles to 0.06",
     m.series_hold([0.06 if n == "door" else p for n, p in zip(names, popen)]),
     ".5f")
V["weak.min"], V["weak.hold"] = min(mins), hold
r.line()
r.line("two dampers in series, both must close: beta-factor (as Chapter 47)")
p1 = p2 = 0.01
beta = 0.10
ind = p1 * p2
ccf = beta * min(p1, p2) + (1.0 - beta) ** 2 * p1 * p2
r.kv("independent product p1 p2", ind, ".4e")
r.kv("with beta = 0.10", ccf, ".4e")
r.kv("ratio", ccf / ind, ".2f")
r.kv("both close (independent)", 1.0 - ind, ".6f")
r.kv("both close (beta)", 1.0 - ccf, ".6f")
r.kv("single damper closes", 1.0 - p1, ".4f")
r.kv("Chapter 47 key isolation_both_fail_beta", c.k47(
    "firewater.isolation_both_fail_beta"), ".6f")
V.update({"weak.ind": ind, "weak.ccf": ccf, "weak.ratio": ccf / ind})

# ------------------------------------------------------------- f_plume
r = rep("f_plume")
H = c.H_RPH
P = c.PLUME
r.line("Ceiling-jet temperature rise (A-1066) at H = 3.2 m")
rows = []
for q in (100.0, 200.0, 400.0, 800.0, 1600.0):
    near = m.ceiling_dt(q, H, 0.0, P["CT_near"], P["CT_far"], P["rH_T"])
    far = m.ceiling_dt(q, H, 3.0, P["CT_near"], P["CT_far"], P["rH_T"])
    rows.append([q, near, far])
    V[f"plume.near.{q:.0f}"], V[f"plume.far.{q:.0f}"] = near, far
r.table(["Q kW", "dT axis K", "dT r=3m K"], rows, [".0f", ".2f", ".2f"])
r.line()
r.kv("axis: dT(2Q)/dT(Q)", V["plume.near.200"] / V["plume.near.100"], ".4f")
r.kv("2^(2/3)", 2 ** (2.0 / 3.0), ".4f")
r.kv("axis: dT(2H)/dT(H) at 400 kW", m.ceiling_dt(400.0, 2 * H, 0.0,
     P["CT_near"], P["CT_far"], P["rH_T"]) / V["plume.near.400"], ".4f")
r.kv("2^(-5/3)", 2 ** (-5.0 / 3.0), ".4f")
r.kv("far: dT(2Q)/dT(Q) at r = 3 m", V["plume.far.200"] /
     V["plume.far.100"], ".4f")
r.kv("switch radius 0.18 H", 0.18 * H, ".4f", "m")
r.line("both forms at r = 0.18 H, 400 kW:")
rs = P["rH_T"] * H
r.kv("  near form", P["CT_near"] * 400 ** (2 / 3) / H ** (5 / 3), ".3f", "K")
r.kv("  far form", P["CT_far"] * (400 / rs) ** (2 / 3) / H, ".3f", "K")
r.kv("jet speed on the axis, 400 kW", m.ceiling_u(400.0, H, 0.0,
     P["Cu_near"], P["Cu_far"], P["rH_u"]), ".3f", "m/s")
r.kv("jet speed at r = 3 m, 400 kW", m.ceiling_u(400.0, H, 3.0,
     P["Cu_near"], P["Cu_far"], P["rH_u"]), ".3f", "m/s")
V["plume.hscale"] = (m.ceiling_dt(400.0, 2 * H, 0.0, P["CT_near"],
                                  P["CT_far"], P["rH_T"])
                     / V["plume.near.400"])

# ------------------------------------------------------------- f_time
r = rep("f_time")
r.line("Detection times at r = 3 m, H = 3.2 m (A-1060, A-1066, A-1067)")
rows = []
for name, a in ALPHAS:
    th, qh = c.heat_act(a)
    ts_ = m.smoke_detector_time(a, c.DET["smoke_Q_kW"], H, c.DET["r_m"], P)
    rows.append([name, ts_, th, qh, th / ts_])
    V[f"time.smoke.{name}"], V[f"time.heat.{name}"] = ts_, th
    V[f"time.heatQ.{name}"] = qh
r.table(["class", "smoke s", "heat s", "Q at heat kW", "ratio"], rows,
        ["s", ".2f", ".2f", ".1f", ".2f"])
r.line()
t200, q200 = c.heat_act(c.ALPHA, rti=200.0)
r.kv("fast, RTI 50: heat time", V["time.heat.fast"], ".2f", "s")
r.kv("fast, RTI 200: heat time", t200, ".2f", "s")
r.kv("fast, RTI 200: Q at activation", q200, ".1f", "kW")
t_nolag = None
for k in range(1, 20000):
    tt = 0.05 * k
    if m.ceiling_dt(c.ALPHA * tt * tt, H, c.DET["r_m"], P["CT_near"],
                    P["CT_far"], P["rH_T"]) >= c.ACT_DT:
        t_nolag = tt
        break
r.kv("fast, no lag (gas reaches 48 K)", t_nolag, ".2f", "s")
r.kv("lag cost", V["time.heat.fast"] - t_nolag, ".2f", "s")
r.kv("smoke: sqrt(10 kW/alpha_fast)", math.sqrt(10.0 / c.ALPHA), ".3f", "s")
r.kv("smoke: transport r/u", V["time.smoke.fast"] - math.sqrt(10.0 / c.ALPHA),
     ".3f", "s")
r.kv("far-field radius at 10 kW, r/H", c.DET["r_m"] / H, ".3f")
V["time.heat_rti200"], V["time.nolag"] = t200, t_nolag
V["time.heat_rti200_Q"] = q200

r.line()
r.line("the same element with the read alternatives")
P33 = dict(P, CT_near=P["CT_near"] / 0.3, CT_far=P["CT_far"] / 0.3)
t33, q33 = m.heat_detector_time(c.ALPHA, H, c.DET["r_m"], c.DET["RTI"], c.ACT_DT, P33)
tsm, qsm = m.heat_detector_time(c.ALPHA, H, c.DET["r_m"], 5.0, 5.0, P)
r.kv("jet 1/0.3 times hotter (layer present)", t33, ".0f", "s")
r.kv("   fire then", q33, ".0f", "kW")
r.kv("smoke detector as RTI 5 and 5 K", tsm, ".0f", "s")
V.update({"time.heat_hotjet": t33, "time.heat_hotjet_Q": q33, "time.smoke_rti5": tsm})
Qd = lambda q, D: q / (c.RHO_A * c.OPEN["T_amb_K"] * math.sqrt(c.G_N) * D ** 2.5)
for q in (100.0, 300.0):
    r.kv(f"flame height, {q:.0f} kW, base 0.8 m and 1.0 m", ", ".join(f"{D * (-1.02 + 3.7 * Qd(q, D) ** 0.4):.1f}" for D in (0.8, 1.0)), "", "m")
r.line("the delay by hand: steps of 20 s, the gas taken in the middle of each step")
td_, V["time.steps"] = 20.0, []
for k in range(8):
    t_ = 20.0 * k + 10.0
    q_ = c.ALPHA * t_ * t_
    g_ = 20 + m.ceiling_dt(q_, H, c.DET["r_m"], P["CT_near"], P["CT_far"], P["rH_T"])
    u_ = m.ceiling_u(q_, H, c.DET["r_m"], P["Cu_near"], P["Cu_far"], P["rH_u"])
    ta_ = c.DET["RTI"] / math.sqrt(u_)
    td_ += 20.0 / ta_ * (g_ - td_)
    V["time.steps"].append([20 * k, 20 * k + 20, q_, g_, u_, ta_, td_])
r.table(["from s", "to s", "Q kW", "gas C", "u m/s", "tau s", "element C"], V["time.steps"], ["d", "d", ".0f", ".1f", ".2f", ".0f", ".1f"])
V["time.small_dT"] = m.ceiling_dt(100.0, H, c.DET["r_m"], P["CT_near"], P["CT_far"], P["rH_T"])
r.kv("small fire: jet at 3 m, and divided by 0.3", f"{V['time.small_dT']:.0f}, {V['time.small_dT'] / 0.3:.0f}", "", "K")
Qs = lambda D: c.Q_ACT / (c.RHO_A * c.OPEN["T_amb_K"] * math.sqrt(c.G_N) * D ** 2.5)
for D in (0.8, 1.2):
    V[f"time.flame{D}"] = D * (-1.02 + 3.7 * Qs(D) ** 0.4)
    r.kv(f"flame height of that fire, base {D} m", V[f"time.flame{D}"], ".1f", "m")
rows = []
h_ = [[2.0 * k] + [m.ceiling_dt(c.ALPHA * (2.0 * k) ** 2, H, c.DET["r_m"], P["CT_near"], P["CT_far"], P["rH_T"])] for k in range(0, 91)]
td_, out_ = 0.0, []
for k in range(0, 1801):
    t_ = 0.1 * k
    q_ = c.ALPHA * t_ * t_
    tg_ = m.ceiling_dt(q_, H, c.DET["r_m"], P["CT_near"], P["CT_far"], P["rH_T"])
    if k % 20 == 0:
        out_.append([t_, 20 + tg_, 20 + td_])
    td_ += 0.1 * math.sqrt(m.ceiling_u(q_, H, c.DET["r_m"], P["Cu_near"], P["Cu_far"], P["rH_u"])) / c.DET["RTI"] * (tg_ - td_)
write_csv("diagrams/data/ch54-lag.csv", ["t", "g", "d"], out_, ".5g")
write_csv("diagrams/data/ch54-grow.csv", ["t", "s", "m", "f", "u"],
          [[t] + [min(m.q_t2(a, t), 2000.0) for _, a in ALPHAS] for t in range(0, 421, 5)], ".5g")
fx = [[t, m.furnace_c(t * 60, 20.0, 345.0)] for t in range(0, 181, 2)]
write_csv("diagrams/data/ch54-furnace.csv", ["t", "T"], fx, ".5g")
prof = []
for i_ in range(0, 101):
    x_ = 0.002 * i_
    prof.append([100 * x_] + [m.erfc_temp(x_, tm * 60, c.ALPHA_WALL, 20.0, 800.0) if x_ > 0 else 800.0 for tm in (10, 30, 60, 120)])
write_csv("diagrams/data/ch54-wall.csv", ["x", "a", "b", "c", "d"], prof, ".5g")
gz = [[y / 100, m.agent_ratio_vented(20.9, y / 100), m.agent_ratio_sealed(20.9, y / 100)] for y in range(1000, 2091, 10)]
write_csv("diagrams/data/ch54-gas.csv", ["y", "v", "s"], gz, ".5g")

# ------------------------------------------------------------- f_vote
r = rep("f_vote")
lam, tau, p = c.VOTE["lambda_false_per_yr"], c.VOTE["window_s"], \
    c.VOTE["p_miss"]
yr = 365.25 * 86400.0
r.kv("false alarms of one detector", lam, ".4f", "1/a")
sp = m.spurious_2oo2(lam, tau)
r.kv("both of two false within the window", sp, ".4e", "1/a")
r.kv("years between such coincidences", 1.0 / sp, ".4g", "a")
r.kv("miss, one detector (1oo1)", p, ".4f")
r.kv("miss, 1oo2 (both miss)", m.miss_1oo2(p), ".5f")
r.kv("miss, 2oo2 (either misses)", 1 - (1 - p) ** 2, ".5f")
r.kv("false alarm rate 1oo2 = 2 lambda", 2 * lam, ".4f", "1/a")
r.kv("false alarm 1oo2 / 1oo1", 2.0, ".1f")
r.kv("window x10: 2oo2 rate", m.spurious_2oo2(lam, 10 * tau), ".4e", "1/a")
r.kv("lambda x2: 2oo2 rate", m.spurious_2oo2(2 * lam, tau), ".4e", "1/a")
V.update({"vote.sp": sp, "vote.miss2": m.miss_1oo2(p),
          "vote.miss22": 1 - (1 - p) ** 2})

# ------------------------------------------------------------- g_water
r = rep("g_water")
S = c.SPR
q_act = c.Q_ACT
r.line("Water demand: the ideal heat balance and the area/density sum")
ideal = m.absorb_kg_s(q_act, S["eta_ideal"], S["cw_kJ_kgK"], S["dT_water_K"],
                      S["hfg_kJ_kg"])
r.kv("fire size when the first head opens", q_act, ".1f", "kW")
r.kv("kJ absorbed per kg: cw dT + hfg", S["cw_kJ_kgK"] * S["dT_water_K"]
     + S["hfg_kJ_kg"], ".1f", "kJ/kg")
r.kv("ideal water at eta 0.5", ideal, ".4f", "kg/s")
r.kv("ideal water at eta 0.5", ideal * 60.0, ".3f", "L/min")
rad = m.open_radius(q_act, c.H_RPH, c.ACT_DT, c.PLUME["CT_far"])
r.kv("radius with dT >= 48 K", rad, ".4f", "m")
area = math.pi * rad * rad
r.kv("ceiling area inside it", area, ".2f", "m2")
sp_ = c.DET["spacing_m"]
nh = math.ceil(area / (sp_ * sp_))
r.kv("heads (area / s^2, rounded up)", nh, "d")
fl = m.sprinkler_demand_l_min(nh, S["density_L_min_m2"], sp_)
r.kv("sprinkler flow", fl, ".1f", "L/min")
r.kv("hose allowance", S["hose_L_min"], ".1f", "L/min")
tot = fl + S["hose_L_min"]
r.kv("demand", tot, ".1f", "L/min")
r.kv("volume over the duration", tot * S["duration_min"] / 1000.0, ".2f", "m3")
r.kv("demand / ideal", tot / (ideal * 60.0), ".1f")
r.kv("sprinkler flow / ideal", fl / (ideal * 60.0), ".1f")
r.kv("rounding 12.75 -> 13: change of flow", (nh - area / (sp_ * sp_))
     * S["density_L_min_m2"] * sp_ * sp_ / fl * 100.0, ".2f", "%")
V.update({"water.ideal_Lmin": ideal * 60.0, "water.radius": rad,
          "water.area": area, "water.heads": nh, "water.sprinkler_Lmin": fl,
          "water.demand_Lmin": tot,
          "water.volume_m3": tot * S["duration_min"] / 1000.0,
          "water.ratio": tot / (ideal * 60.0)})
r.line()
r.line("sensitivity (one input at a time, heads rounded up)")
rows = []
for lab, dens, fire in (("density 6", 6.0, q_act), ("density 8", 8.0, q_act),
                        ("Q x0.5", 6.0, 0.5 * q_act),
                        ("Q x1.5", 6.0, 1.5 * q_act)):
    rd = m.open_radius(fire, c.H_RPH, c.ACT_DT, c.PLUME["CT_far"])
    n_ = math.ceil(math.pi * rd * rd / (sp_ * sp_))
    rows.append([lab, rd, n_, m.sprinkler_demand_l_min(n_, dens, sp_)])
    V[f"water.sens.{lab}"] = m.sprinkler_demand_l_min(n_, dens, sp_)
r.table(["case", "radius m", "heads", "flow L/min"], rows,
        ["s", ".3f", "d", ".1f"])

# ------------------------------------------------------------- g_gas
r = rep("g_gas")
y0, y1 = c.GAS["O2_amb_pct"], c.GAS["O2_target_pct"]
Vr = c.GAS["room_V_m3"]
xv, xs = m.agent_ratio_vented(y0, y1), m.agent_ratio_sealed(y0, y1)
r.kv("oxygen, ambient and target", y0, ".1f", "%")
r.kv("target", y1, ".1f", "%")
r.kv("vented: ln(y0/y)", xv, ".4f")
r.kv("sealed: y0/y - 1", xs, ".4f")
r.kv("room volume", Vr, ".1f", "m3")
r.kv("agent volume, vented", xv * Vr, ".2f", "m3")
r.kv("agent volume, sealed", xs * Vr, ".2f", "m3")
r.kv("sealed / vented", xs / xv, ".4f")
r.kv("small-change check ln(1+x) at y0/y=1.05", math.log(1.05) / 0.05, ".4f")
r.kv("vented, target 16 %", m.agent_ratio_vented(y0, 16.0) * Vr, ".2f", "m3")
r.kv("vented, target 12 %", m.agent_ratio_vented(y0, 12.0) * Vr, ".2f", "m3")
r.kv("vented, target 10 %", m.agent_ratio_vented(y0, 10.0) * Vr, ".2f", "m3")
V.update({"gas.xv": xv, "gas.xs": xs, "gas.Vv": xv * Vr, "gas.Vs": xs * Vr,
          "gas.V16": m.agent_ratio_vented(y0, 16.0) * Vr,
          "gas.V12": m.agent_ratio_vented(y0, 12.0) * Vr})

# ------------------------------------------------------------- g_where
r = rep("g_where")
w = c.SCORE["suppression_w"]
names = list(c.SCORE["suppression_options"])
scores = c.SCORE["suppression_scores"]
crit = c.SCORE["suppression_names"]
r.line("criteria: " + ", ".join(x[:5] for x in crit))
r.line("weights : " + ", ".join(f"{x:.2f}" for x in w))
rows = []
for n in names:
    s = sum(a * b for a, b in zip(w, scores[n]))
    rows.append([n] + scores[n] + [s])
    V[f"where.score.{n}"] = s
r.table(["option", "cont", "prod", "pers", "reac", "score"], rows,
        ["s", "d", "d", "d", "d", ".3f"])
r.line()
best = max(names, key=lambda n: V[f"where.score.{n}"])
r.line(f"highest score: {best}")


def score_w(n, wp):
    """personnel weight wp, the others scaled to keep the sum at 1."""
    rest = [x for i, x in enumerate(w) if i != 2]
    fac = (1 - wp) / sum(rest)
    ww = [rest[0] * fac, rest[1] * fac, wp, rest[2] * fac]
    return sum(a * b for a, b in zip(ww, scores[n]))


r.line("personnel weight varied, others rescaled")
rows = []
for wp in (0.05, 0.20, 0.40, 0.60):
    sc = {n: score_w(n, wp) for n in names}
    rows.append([wp] + [sc[n] for n in names] + [max(sc, key=sc.get)])
    V[f"where.top.{wp:.2f}"] = max(sc, key=sc.get)
r.table(["w_pers", "sprinkler", "mist", "clean", "inert", "top"], rows,
        [".2f", ".3f", ".3f", ".3f", ".3f", "s"])
# weight at which clean agent and inert gas swap
lo, hi = 0.0, 0.99
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if score_w("inert gas", mid) > score_w("clean agent", mid):
        lo = mid
    else:
        hi = mid
r.line()
r.kv("w_pers at which inert and clean tie", lo, ".4f")
V["where.cross"] = lo

# ------------------------------------------------------------- h_layer
r = rep("h_layer")
r.line("one room, the smoke layer of a growing fire and of the small fire")
QC = c.SMOKE["convective_fraction"] * c.PUZ["Q_max_kW"]
for z in (3.0, 2.1, 2.0, 1.0):
    mp = m.plume_mdot(QC, z, c.SMOKE["c_plume"], 0.0)
    r.kv(f"small fire: plume flow at {z} m", mp, ".3f", "kg/s")
    V[f"layer.mp{z}"], V[f"layer.v{z}"] = mp, mp / c.RHO_A
r.kv("   volume of cold air per second at 2.0 m", V["layer.v2.0"], ".3f", "m3/s")
a_ = (c.G_N * c.RHO_A ** 2 / (c.OPEN["cp_air_kJ_kgK"] * c.OPEN["T_amb_K"])) ** (1 / 3)
V["layer.c_from_form"] = 0.196 * a_
V["layer.corr_from_form"] = 2.9 / (math.sqrt(c.G_N) * c.RHO_A * c.OPEN["cp_air_kJ_kgK"] * c.OPEN["T_amb_K"]) ** (2 / 3)
r.kv("coefficient from the dimensional form", V["layer.c_from_form"], ".4f")
r.kv("second coefficient", V["layer.corr_from_form"], ".4f")
G_ = {n: zone.run(c.room(), dict(alpha=a, Q_max=None), t_end=300.0, dt=0.1, trace=True) for n, a in ALPHAS}
rows = []
for n, a in ALPHAS:
    tc = m.layer_time_closed(a, c.A_RPH, c.H_RPH, c.SMOKE["z_tenable_m"], c.RHO_A, c.SMOKE["c_plume"], c.SMOKE["convective_fraction"])
    tn = zone.time_to(G_[n]["rows"], c.SMOKE["z_tenable_m"])
    V[f"layer.closed.{n}"], V[f"layer.zone.{n}"] = tc, tn
    rows.append([n, tc, tn, 100 * (tc / tn - 1)])
r.table(["growth", "closed s", "zone s", "closed over zone %"], rows, ["s", ".1f", ".1f", ".1f"])
z2 = zone.run(c.room(area=2 * c.A_RPH), dict(alpha=c.ALPHA, Q_max=None), t_end=300.0, dt=0.1, trace=True)
V["layer.zone.area2"] = zone.time_to(z2["rows"], 2.0)
V["layer.zone.noexp"] = zone.time_to(zone.run(c.room(share=0.0), dict(alpha=c.ALPHA, Q_max=None), t_end=100.0, dt=0.1, trace=True)["rows"], 2.0)
r.kv("floor twice as large", V["layer.zone.area2"], ".1f", "s")
r.kv("no expansion", V["layer.zone.noexp"], ".1f", "s")
r.kv("fast fire when the layer is at 2 m", m.q_t2(c.ALPHA, V["layer.zone.fast"]), ".0f", "kW")
V["layer.Q_at_2m"] = m.q_t2(c.ALPHA, V["layer.zone.fast"])
write_csv("diagrams/data/ch54-layer.csv", ["t", "f", "m"],
          [[x["t"], x["z"], y["z"]] for x, y in zip(G_["fast"]["rows"][::20], G_["medium"]["rows"][::20])], ".5g")
r.kv("air in the closed room", c.RHO_A * c.A_RPH * c.H_RPH, ".0f", "kg")
V["o2.air_kg"] = c.RHO_A * c.A_RPH * c.H_RPH
V["o2.MJ"] = V["o2.air_kg"] * c.OPEN["E_air_MJ_per_kg"]
V["o2.t_all"] = (3 * V["o2.MJ"] * 1000 / c.ALPHA) ** (1 / 3)
V["o2.t_vent"] = m.t_to_q(c.ALPHA, V["vent.q_kw"])
r.kv("heat that air can support", V["o2.MJ"], ".0f", "MJ")
r.kv("fast fire has used all of it after", V["o2.t_all"], ".0f", "s")
r.kv("fast fire would reach the door limit at", V["o2.t_vent"], ".0f", "s")

# ------------------------------------------------------------- h_press
r = rep("h_press")


def cold_p_(v):
    """Room pressure (against outside) at which the two gaps let the volume v out."""
    from scipy.optimize import brentq
    return brentq(lambda p: zone.orifice(c.NET51["A_corr_lab_m2"], p - c.P51[0], c.CD51, c.RHO_A)
                  + zone.orifice(c.NET51["A_lab_out_m2"], p, c.CD51, c.RHO_A) - v, -5000, 50000)


r.line("expansion flow against Chapter 51's fan")
for q in (100.0, 200.0, 500.0, 1000.0):
    V[f"press.v{q:.0f}"] = m.expansion_flow(q, c.GAM, c.P0, c.SHARE)
    r.kv(f"{q:.0f} kW: share 0.3 and ideal limit",
         f"{V[f'press.v{q:.0f}']:.4f}  {m.expansion_flow(q, c.GAM, c.P0):.4f}", "", "m3/s")
r.kv("energy needed per m3 of gas", c.H_VOL / 1000, ".1f", "kJ/m3")
r.kv("room pressure, Chapter 51", c.P51[1], ".3f", "Pa")
r.kv("corridor pressure", c.P51[0], ".3f", "Pa")
r.kv("fan plus flow to the cell", c.FAN, ".4f", "m3/s")
flip, flip1 = m.q_flip_kw(c.FAN, c.GAM, c.P0, c.SHARE), m.q_flip_kw(c.FAN, c.GAM, c.P0)
V.update({"press.flip": flip, "press.flip_ideal": flip1, "press.t_flip": m.t_to_q(c.ALPHA, flip), "press.H": c.H_VOL / 1000,
          "press.p_lab": c.P51[1], "press.p_cor": c.P51[0], "press.fan": c.FAN, "press.q_lh": c.Q_LH})
r.kv("fire whose expansion equals that flow", flip, ".1f", "kW")
r.kv("   ideal limit, share 1", flip1, ".1f", "kW")
r.kv("fast fire reaches it at", V["press.t_flip"], ".1f", "s")
A2 = c.NET51["A_corr_lab_m2"] + c.NET51["A_lab_out_m2"]
for q in (100.0, 1000.0):
    V[f"press.dp{q:.0f}"] = m.leak_dp(m.expansion_flow(q, c.GAM, c.P0, c.SHARE), c.CD51, A2, c.RHO_A)
    r.kv(f"{q:.0f} kW in the tight room: pressure on its gaps", V[f"press.dp{q:.0f}"], ".1f", "Pa")
ve_ = V["press.v100"]
pr_ = cold_p_(ve_)
V["press.p100"], V["press.q_cor"], V["press.q_out"] = pr_, zone.orifice(c.NET51["A_corr_lab_m2"], pr_ - c.P51[0], c.CD51, c.RHO_A), \
    zone.orifice(c.NET51["A_lab_out_m2"], pr_, c.CD51, c.RHO_A)
r.kv("100 kW, two neighbours: room pressure against outside", pr_, ".2f", "Pa")
r.kv("   to the corridor, to the outside", f"{V['press.q_cor']:.4f}, {V['press.q_out']:.4f}", "", "m3/s")
q_o = zone.orifice(c.NET51["A_lab_out_m2"], c.P51[0], c.CD51, c.RHO_A)
V["press.q_turn"] = m.q_flip_kw(c.FAN + q_o, c.GAM, c.P0, c.SHARE)
r.kv("no flow in the door gap: out through the outer wall", q_o, ".4f", "m3/s")
r.kv("   fire for that", V["press.q_turn"], ".0f", "kW")
r.kv("fan equals expansion with share 0.4", m.q_flip_kw(c.FAN, c.GAM, c.P0, 0.4), ".0f", "kW")
r.kv("heat to double 1 m3 of cold air", c.RHO_A * c.OPEN["cp_air_kJ_kgK"] * c.OPEN["T_amb_K"], ".0f", "kJ")
r.line()
r.line("NIST SP 1013-1, closed test room (21.66 x 7.04 x 3.82 m): peak pressure")
TESTS = [(1, 350, 59.7, 263, 0.708), (2, 1000, 293.1, 223, 0.744), (7, 350, 48.3, 210, 0.812), (8, 1000, 193.7, 198, 0.803),
         (13, 2000, 243.2, 450, 0.657)]
rows = []
for n, q, dp, C_, e_ in TESTS:
    A_ = C_ * dp ** (e_ - 0.5) * 1e-4
    v = A_ * math.sqrt(2 * dp / c.RHO_A)
    s1, s2 = v / m.expansion_flow(q, c.GAM, c.P0), 0.6 * v / m.expansion_flow(q, c.GAM, c.P0)
    rows.append([n, q, dp, A_ * 1e4, s1, s2])
    V[f"nist.{n}.s1"], V[f"nist.{n}.s2"] = s1, s2
r.table(["test", "kW", "Pa", "leak cm2", "share, Cd=1", "share, Cd=0.6"], rows, ["d", "d", ".1f", ".0f", ".2f", ".2f"])

# ------------------------------------------------------------- h_filter
r = rep("h_filter")
FL = c.FILT
dT = lambda q, v: c.SHARE * q / (v * c.RHO_A * c.OPEN["cp_air_kJ_kgK"])
r.line("gas at the filter: heat kept in the gas over the air drawn")
for q in (100.0, 300.0):
    for v in (c.FAN, 0.6):
        cold = v - m.expansion_flow(q, c.GAM, c.P0, c.SHARE)      # the fan takes a volume of hot gas
        V[f"filt.cold.{q:.0f}.{v:.2f}"] = cold
        V[f"filt.dT.{q:.0f}.{v:.2f}"] = dT(q, cold) if cold > 0 else None
        r.kv(f"{q:.0f} kW, fan {v:.2f} m3/s: cold air in, rise", f"{cold:.4f} m3/s, " + (f"{dT(q, cold):.0f} K" if cold > 0 else "no steady state"))
V["filt.hot_300"] = c.SHARE * 300 / (100 * c.RHO_A * c.OPEN["cp_air_kJ_kgK"]) + m.expansion_flow(300.0, c.GAM, c.P0, c.SHARE)
V["filt.vneed_300"] = c.SHARE * 300 / (100 * c.RHO_A * c.OPEN["cp_air_kJ_kgK"])
r.kv("cold air per second for 300 kW and 100 K", V["filt.vneed_300"], ".2f", "m3/s")
Mfuel = c.PUZ["Q_max_kW"] * 600 / (FL["heat_of_comb_MJ_kg"] * 1000)
r.kv("fuel burned in 600 s at 100 kW", Mfuel, ".1f", "kg")
r.kv("the fan that brings 300 kW to 100 K carries hot gas", V["filt.hot_300"], ".2f", "m3/s")
V["filt.MJ"] = sum(zone.fire_q(0.5 * k + 0.25, c.SMALL) * 0.5 for k in range(1200)) / 1000
r.kv("heat of the small fire in 600 s, with its growth", V["filt.MJ"], ".1f", "MJ")
for y in (0.0014, FL["soot_yield"], 0.098):
    mg = Mfuel * y * 1000
    dp = m.filter_dp(FL["dp0_Pa"], FL["kL_Pa_per_g_m2"], mg, FL["filter_area_m2"])
    V[f"filt.soot.{y}"], V[f"filt.dp.{y}"] = mg, dp
    r.kv(f"soot yield {y}: mass, pressure drop", f"{mg:.1f} g, {dp:.0f} Pa")
V["filt.m_lim"] = (FL["fan_dp_Pa"] - FL["dp0_Pa"]) * FL["filter_area_m2"] / FL["kL_Pa_per_g_m2"]
r.kv("soot that brings the drop to 1000 Pa", V["filt.m_lim"], ".0f", "g")
V["filt.fuel_lim_foam"] = V["filt.m_lim"] / 1000 / 0.098
V["filt.fuel_lim_card"] = V["filt.m_lim"] / 1000 / 0.0014
r.kv("   fuel with yield 0.098 and 0.0014", f"{V['filt.fuel_lim_foam']:.1f}, {V['filt.fuel_lim_card']:.0f} kg")

# ------------------------------------------------------------- h_prio
r = rep("h_prio")
ST = c.STRAT
res = {}
for n, k in (("A", dict(fan=c.FAN)),
             ("B", dict(fan=ST["smoke_extract_m3_s"], A_make=ST["makeup_m2"], y_make=ST["makeup_top_m"])),
             ("D", dict(fan=0.0))):
    x = zone.run(c.room(**k), c.SMALL, t_end=ST["horizon_s"], dt=0.5, trace=True)
    res[n] = dict(t2=zone.time_to(x["rows"], c.SMOKE["z_tenable_m"]), z=x["z"], T=x["T"] - 273.15, cor=x["vol"], out=x["vout"], fan=x["vfan"],
                  soot={k_: v_ / x["soot"]["made"] for k_, v_ in x["soot"].items()})
res["C"] = dict(res["B"])
rows = []
for n in "ABCD":
    x = res[n]
    unf = x["out"] + x["cor"] + (x["fan"] if n == "C" else 0.0)
    fil = 0.0 if n == "C" else x["fan"]
    rows.append([n, x["t2"], x["z"], x["T"], x["cor"], x["out"], fil, unf])
    V.update({f"strat.{n}.t2": x["t2"], f"strat.{n}.z": x["z"], f"strat.{n}.T": x["T"], f"strat.{n}.cor": x["cor"], f"strat.{n}.out": x["out"],
              f"strat.{n}.fil": fil, f"strat.{n}.unf": unf})
for n in "ABCD":
    s_ = res[n]["soot"]
    V.update({f"soot.{n}.filter": 0.0 if n == "C" else s_["fan"], f"soot.{n}.cor": s_["cor"], f"soot.{n}.room": s_["room"],
              f"soot.{n}.out": s_["out"] + (s_["fan"] if n == "C" else 0.0)})
r.line("small fire, 600 s; A fan, B smoke extract through filter, C past it, D tight")
r.table(["way", "2 m s", "z end m", "T end C", "corr m3", "gaps m3", "filt m3", "unfilt m3"], rows,
        ["s", ".1f", ".2f", ".0f", ".1f", ".1f", ".1f", ".1f"])
r.line("share of the soot made in 600 s, per cent")
r.table(["way", "filter", "corridor", "outside", "room"],
        [[n] + [100 * V[f"soot.{n}.{k_}"] for k_ in ("filter", "cor", "out", "room")] for n in "ABCD"], ["s", ".1f", ".1f", ".1f", ".1f"])
r.kv("way B over way A: volume at the filter", V["strat.B.fil"] / V["strat.A.fil"], ".2f")
r.kv("   soot at the filter", V["soot.B.filter"] / V["soot.A.filter"], ".2f")
r.kv("way C over way D: volume, soot outside the room", f"{V['strat.C.unf'] / V['strat.D.unf']:.1f}, "
     f"{(V['soot.C.out'] + V['soot.C.cor']) / (V['soot.D.out'] + V['soot.D.cor']):.1f}")
from scipy.optimize import brentq  # noqa: E402


def cold_p(pull, extra=0.0):
    """Room pressure (against outside) that draws `pull` of cold air through the gaps and an opening `extra` to outside."""
    o = zone.orifice
    return brentq(lambda p: o(c.NET51["A_corr_lab_m2"], p - c.P51[0], c.CD51, c.RHO_A)
                  + o(c.NET51["A_lab_out_m2"] + extra, p, c.CD51, c.RHO_A) + pull, -5000, 5000)


for n_, e_ in (("noinlet", 0.0), ("inlet", ST["makeup_m2"])):
    p_ = cold_p(ST["smoke_extract_m3_s"], e_)
    V[f"strat.p_{n_}"], V[f"strat.pc_{n_}"] = p_, p_ - c.P51[0]
    r.kv(f"strong extract, {n_}: outside, corridor", f"{p_:.1f}, {p_ - c.P51[0]:.1f}", "", "Pa")
    r.kv("   force on the door, at its handle",
         f"{-V[f'strat.pc_{n_}'] * c.ROOM['rph_door_w_m'] * c.ROOM['rph_door_h_m']:.0f}, {-V[f'strat.pc_{n_}'] * c.ROOM['rph_door_w_m'] * c.ROOM['rph_door_h_m'] / 2:.0f}", "", "N")
V["strat.dp_noinlet"] = m.leak_dp(ST["smoke_extract_m3_s"], c.CD51, A2, c.RHO_A)
V["strat.dp_inlet"] = m.leak_dp(ST["smoke_extract_m3_s"], c.CD51, A2 + ST["makeup_m2"], c.RHO_A)
r.kv("suction without a make-up opening", V["strat.dp_noinlet"], ".0f", "Pa")
r.kv("   with it", V["strat.dp_inlet"], ".1f", "Pa")
V["strat.zsteady"] = ((ST["smoke_extract_m3_s"] - m.expansion_flow(100.0, c.GAM, c.P0, c.SHARE)) * c.RHO_A
                      / (c.SMOKE["c_plume"] * QC ** (1 / 3))) ** 0.6
r.kv("height at which plume plus expansion equals extract", V["strat.zsteady"], ".2f", "m")

# ------------------------------------------------------------- i_egress
r = rep("i_egress")
E = c.EGR
tdet = V["time.smoke.fast"]
trav = m.travel_time(E["path_m"], E["walk_m_s"])
tq = m.door_queue(E["people"], E["flow_per_m_s"], E["door_w_m"])
tm = m.monitor_queue(E["people"], E["monitor_s_per_person"])
r.line("time needed to leave the sample room")
r.kv("smoke detection", tdet, ".2f", "s")
r.kv("alarm and verification", E["t_alarm_s"], ".1f", "s")
r.kv("pre-movement", E["t_premove_s"], ".1f", "s")
r.kv("walk 18 m at 1.2 m/s", trav, ".2f", "s")
r.kv("queue at a 0.9 m door, 8 people", tq, ".2f", "s")
rset = tdet + E["t_alarm_s"] + E["t_premove_s"] + trav + tq
r.kv("RSET without a monitor", rset, ".2f", "s")
r.kv("personnel monitor in series: 8 x 20 s", tm, ".1f", "s")
r.kv("RSET with the monitor in the path", rset + tm, ".2f", "s")
r.line()
r.line("time to 2.0 m of the four ways (small fire), and the growing fires")
rows = []
for n in "ABCD":
    a2 = res[n]["t2"]
    V[f"egr.margin.{n}"] = a2 - rset
    rows.append([n, a2, a2 - rset])
for n in ("fast", "medium"):
    a2 = V[f"layer.zone.{n}"]
    V[f"egr.margin.{n}"] = a2 - rset
    rows.append([n, a2, a2 - rset])
r.table(["case", "time to 2 m s", "minus needed s"], rows, ["s", ".1f", ".1f"])
r.line()
r.kv("detection part of RSET", tdet / rset * 100.0, ".1f", "%")
r.kv("pre-movement part of RSET", E["t_premove_s"] / rset * 100.0, ".1f",
     "%")
r.kv("travel + queue part", (trav + tq) / rset * 100.0, ".1f", "%")
r.kv("RSET if heat detection (RTI 50) replaces smoke", rset - tdet +
     V["time.heat.fast"], ".1f", "s")
r.kv("people x2: queue", m.door_queue(2 * E["people"], E["flow_per_m_s"],
     E["door_w_m"]), ".2f", "s")
r.kv("door 1.8 m: queue", m.door_queue(E["people"], E["flow_per_m_s"],
     2 * E["door_w_m"]), ".2f", "s")
V.update({"egr.det": tdet, "egr.travel": trav, "egr.queue": tq,
          "egr.rset": rset, "egr.monitor": tm,
          "egr.rset_heat": rset - tdet + V["time.heat.fast"],
          "egr.queue_x2": m.door_queue(2 * E["people"], E["flow_per_m_s"],
                                       E["door_w_m"]),
          "egr.queue_door2": m.door_queue(E["people"], E["flow_per_m_s"],
                                          2 * E["door_w_m"])})

# ------------------------------------------------------------- i_water
r = rep("i_water")
m47 = None
try:
    from homayoun.chapters import load
    m47 = load(47, "model")
except Exception as exc:   # pragma: no cover
    r.line(f"Chapter 47 model not importable: {exc}")
FW47 = c.data.reg("gt.firewater")
RF47 = c.data.reg("gt.rainfall")
dur = FW47["duration_min"]
idf = m47.idf(RF47["idf_a_mm_h"], RF47["idf_b_min"], RF47["idf_c"], dur)
depth = idf * dur / 60.0
base = m47.retention_volume(FW47["flow_L_min"], dur, depth,
                            FW47["catchment_m2"], FW47["runoff_C"],
                            FW47["spill_m3"], FW47["freeboard_fraction"])
mine = m47.retention_volume(V["water.demand_Lmin"], dur, depth,
                            FW47["catchment_m2"], FW47["runoff_C"],
                            FW47["spill_m3"], FW47["freeboard_fraction"])
r.line("Chapter 47's retention sum, with the fire-water flow replaced")
r.kv("duration (Chapter 47, held)", dur, ".0f", "min")
r.kv("rain depth for that duration (held)", depth, ".3f", "mm")
r.kv("Ch. 47 flow", FW47["flow_L_min"], ".1f", "L/min")
r.kv("this chapter's demand", V["water.demand_Lmin"], ".1f", "L/min")
r.line()
rows = [["Ch. 47 flow", base["firewater"], base["rain"], base["spill"],
         base["sum"], base["design"]],
        ["this demand", mine["firewater"], mine["rain"], mine["spill"],
         mine["sum"], mine["design"]]]
r.table(["case", "fire m3", "rain m3", "spill m3", "sum m3", "design m3"],
        rows, ["s", ".3f", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.kv("published key firewater.retention_design_m3",
     c.k47("firewater.retention_design_m3"), ".4f", "m3")
r.kv("design, this demand / Chapter 47", mine["design"] / base["design"],
     ".4f")
r.kv("fire-water share, Ch. 47 flow", base["firewater"] / base["sum"], ".4f")
r.kv("fire-water share, this demand", mine["firewater"] / mine["sum"], ".4f")
r.kv("fire-water volume at 60 min (the demand's own duration)",
     V["water.volume_m3"], ".3f", "m3")
r.kv("fire-water volume at 120 min", mine["firewater"], ".3f", "m3")
r.kv("ratio 120 min / 60 min", mine["firewater"] / V["water.volume_m3"],
     ".3f")
V.update({"fw.base_design": base["design"], "fw.base_fire": base["firewater"],
          "fw.mine_design": mine["design"], "fw.mine_fire": mine["firewater"],
          "fw.mine_sum": mine["sum"], "fw.base_sum": base["sum"],
          "fw.rain": base["rain"], "fw.depth": depth,
          "fw.ch47_key": c.k47("firewater.retention_design_m3"),
          "fw.dur": dur})

# ------------------------------------------------------------- i_contam
r = rep("i_contam")
L_pl = c.F("sprinkler")  # placeholder to keep the group read explicit
liq = c.data.reg("waste.liquid_streams")
plc55 = liq["discharge_placeholder_Bq_L"]
inv47 = FW47["we4_inventory_MBq"]
T18 = c.T("F-18")
Vs = mine["sum"]
ref47 = 1.0e4 / 1000.0     # Chapter 47's reference 1e4 Bq/m3 in Bq/L


def hold_h(act_bq, vol_m3, level_bq_l):
    conc = act_bq / (vol_m3 * 1000.0)
    return (T18 * math.log2(conc / level_bq_l) / 3600.0
            if conc > level_bq_l else 0.0), conc


r.line("Activity washed into the retained water (F-18, tag a half-life)")
r.kv("inventory in the room (Chapter 47 WE 47-4)", inv47, ".1f", "MBq")
r.kv("half-life of F-18", T18 / 3600.0, ".4f", "h")
r.line()
rows = []
for lab, frac, vol, lvl in (
        ("Ch. 47 basis: all, 443 m3, 10 Bq/L", 1.0,
         base["sum"], ref47),
        ("same, volume of this chapter", 1.0, mine["sum"], ref47),
        ("same, Chapter 55 placeholder", 1.0, mine["sum"], plc55),
        ("wash fraction 0.10", c.WATER["wash_fraction"], mine["sum"], plc55),
        ("wash 0.10, level 10 Bq/L", c.WATER["wash_fraction"], mine["sum"],
         ref47)):
    th, conc = hold_h(frac * inv47 * 1e6, vol, lvl)
    rows.append([lab, frac, vol, conc, lvl, th])
    V[f"contam.{lab}"] = th
    V[f"contam.conc.{lab}"] = conc
r.table(["case", "frac", "vol m3", "C Bq/L", "level", "hold h"], rows,
        ["s", ".2f", ".1f", ".1f", ".1f", ".2f"])
r.line()
r.line("dilution is logarithmic: a doubled volume saves one half-life")
th1, _ = hold_h(inv47 * 1e6, mine["sum"], ref47)
th2, _ = hold_h(inv47 * 1e6, 2 * mine["sum"], ref47)
r.kv("hold, water vol V (no freeboard)", th1, ".3f", "h")
r.kv("hold, water vol 2 V (no freeboard)", th2, ".3f", "h")
r.kv("saving", th1 - th2, ".4f", "h")
r.kv("one half-life of F-18", T18 / 3600.0, ".4f", "h")
r.kv("pump 10 m3/h, water vol V (no freeboard)", mine["sum"] / 10.0,
     ".2f", "h")
r.kv("pump 10 m3/h, water vol 2 V (no freeboard)",
     2 * mine["sum"] / 10.0, ".2f", "h")
V.update({"contam.save": th1 - th2, "contam.pump": mine["sum"] / 10.0,
          "contam.hl_h": T18 / 3600.0})
h55 = c.data.reg("waste.liquid_streams")
r.line()
r.kv("Chapter 55 key tank.hold_pulse_h", json.load(open(os.path.join(
    c.COMP, "ch55", "expected", "handover.json"), encoding="utf-8"))[
    "tank.hold_pulse_h"]["value"], ".3f", "h")
r.kv("Chapter 55 key tank.hold_uniform_h", json.load(open(os.path.join(
    c.COMP, "ch55", "expected", "handover.json"), encoding="utf-8"))[
    "tank.hold_uniform_h"]["value"], ".3f", "h")
r.kv("Chapter 55 discharge placeholder", plc55, ".1f", "Bq/L")
r.kv("Chapter 47 reference level", ref47, ".1f", "Bq/L")
r.kv("ratio of the two placeholders", plc55 / ref47, ".1f")

# ------------------------------------------------------------- c_fha
r = rep("c_fha")
r.line("time line of the sample room, seconds from the first flame")
for lab, tv in (("smoke detector (10 kW and travel)", V["time.smoke.fast"]), ("fire of 100 kW", m.t_to_q(c.ALPHA, 100.0)),
                ("fast fire: expansion equals the exhaust flow", V["press.t_flip"]),
                ("fast fire: smoke layer at 2.0 m, closed room", V["layer.zone.fast"]),
                ("fast fire: first heat element opens", c.T_ACT)):
    r.line(f"{lab:.<52}{tv:>8.0f}")

# ------------------------------------------------------------- side numbers of the lessons and boxes
r = rep("side")
aF, tM = c.ALPHA, V["grow.t1MW.fast"]
r.kv("fuel for 100 kW at 20 MJ/kg", 100 / 20.0, ".1f", "g/s")
r.kv("alpha from 250 kW/m2 and 7.7 mm/s", math.pi * 250 * 0.0077 ** 2, ".4f", "kW/s2")
r.kv("fast fire to 1 MW: energy", aF * tM ** 3 / 3000, ".1f", "MJ")
r.kv("   over the room's load", 100 * aF * tM ** 3 / 3000 / V["load.rph.MJ"], ".2f", "%")
r.kv("   part of it in the last quarter of the time", 100 * (1 - 0.75 ** 3), ".0f", "%")
r.kv("filter room over laboratory: energy", V["load.flt.MJ"] / V["load.rph.MJ"], ".2f")
r.kv("weeks of dry waste that double the load", V["load.rph.MJ"] / V["rad.waste_wk_MJ"], ".1f")
r.kv("dry waste per week", V["rad.waste_wk_MJ"] / c.A_RPH, ".0f", "MJ/m2")
r.kv("fast fire up to the door limit: energy", aF * V["o2.t_vent"] ** 3 / 3000, ".0f", "MJ")
r.kv("   over the room's load", 100 * aF * V["o2.t_vent"] ** 3 / 3000 / V["load.rph.MJ"], ".1f", "%")
r.kv("time at which the fast fire has used all air", (3 * V["o2.MJ"] * 1000 / aF) ** (1 / 3), ".0f", "s")
r.kv("longest step for a 1 cm sheet", 0.01 ** 2 / 2 / c.ALPHA_WALL, ".0f", "s")
r.kv("furnace curve: rise per doubling of time", c.WALL["curve_coef_K"] * math.log10(2), ".0f", "K")
r.kv("100 seals with 0.005: all sound", 0.995 ** 100, ".2f")
r.kv("10 detectors at 0.5 per year: days between alarms", 365.25 / 5, ".0f")
r.kv("missed by both, tenth part shared", 0.1 * c.VOTE["p_miss"] + (0.9 * c.VOTE["p_miss"]) ** 2, ".4f")
x = zone.run(c.room(), dict(alpha=aF, Q_max=None), t_end=V["layer.zone.fast"], dt=0.1, trace=True)
V["side.layer_kg"] = c.RHO_A * c.OPEN["T_amb_K"] / x["T"] * c.A_RPH * (c.H_RPH - x["z"])
V["side.fuel_kg"] = aF * V["layer.zone.fast"] ** 3 / 3 / 20000
r.kv("layer at 2 m, growing fire: gas, fuel burned", f"{V['side.layer_kg']:.0f}, {V['side.fuel_kg']:.2f}", "", "kg")
zz, tt = [c.H_RPH, c.H_RPH], [0.0, 0.0]
for i_, second in enumerate((0.0, 0.0018)):                        # the plume with and without its small second term, no expansion
    while zz[i_] > 2.0:
        qc_ = 0.7 * aF * tt[i_] ** 2
        zz[i_] -= 0.01 * (0.071 * qc_ ** (1 / 3) * zz[i_] ** (5 / 3) + second * qc_) / (c.RHO_A * c.A_RPH)
        tt[i_] += 0.01
r.kv("layer at 2 m without, with the plume's second term", f"{tt[0]:.0f}, {tt[1]:.0f}", "", "s")
for n_ in (1, 2, 10):
    r.kv(f"gas in {n_} portions: room volumes", n_ * ((20.9 / 14.0) ** (1 / n_) - 1), ".3f")
r.kv("same gas in ten minutes: pressure", c.m.leak_dp(V["gas.Vv"] / 600, c.CD51, A2, c.RHO_A), ".1f", "Pa")
r.kv("same gas in one minute: pressure", c.m.leak_dp(V["gas.Vv"] / 60, c.CD51, A2, c.RHO_A), ".0f", "Pa")
r.kv("retention per 100 L/min in 120 min with margin", 0.1 * 120 * 1.2, ".1f", "m3")
r.kv("F-18: half-life times log2(100)", T18 / 3600 * math.log2(100), ".1f", "h")
r.kv("2000 MBq of F-18 after 18 h", 2000 * 0.5 ** (18 * 3600 / T18), ".1f", "MBq")
r.kv("both dampers fail, tenth part shared", V["weak.ccf"], ".5f")

# ------------------------------------------------------------- write
if __name__ == "__main__":
    for key, rp in R.items():
        rp.save(c.out("l_" + key))
    path = os.path.join(c.ROOT, "companion", "ch54", "expected",
                        "values.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, indent=1, sort_keys=True, ensure_ascii=False)
        fh.write(chr(10))
