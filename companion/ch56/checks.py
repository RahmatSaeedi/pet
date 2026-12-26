r"""Chapter 56 checks: every verification quoted in the lessons, each with what DIFFERS between
the two routes.  Writes expected/checks.txt and expected/checks.json (unrounded values, read by
gen_tables and handover).  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import Report, ROOT

g, bar = c.G, 1.0e5
V = {}
rows = []                                    # (id, what, route A, route B, differs, independence, value)


def add(key, what, a, b, differs, indep, val):
    rows.append((key, what, a, b, differs, indep, val))
    V[key] = val


# 1. density of nitrogen: ideal gas against the table of Chapter 29
rho_id = m.density_ideal(c.P0, 293.15, c.M_N2 * 1e-3, c.R) * 1e-3
add("n2_density", "N2 density at 1 atm, 293.15 K", "p M/(R T) from atomic weight and R",
    "Chapter 29 table value", "different data: constants against a tabulated measurement",
    "independent", 100 * (rho_id / c.CH29_RHO["value"] - 1.0))

# 2. transit: closed form against RK4
PNE, Ac, D, L = c.PNE, c.A_TUBE, c.D_TUBE, c.PNE["L_m"]
dp_net = c.DP_PA - PNE["friction_N"] / Ac
rho = m.density_ideal(c.P0 + 0.5 * dp_net, PNE["T_K"], c.M_AIR * 1e-3, c.R)
u, f, re = m.steady_speed(dp_net, L, D, rho, c.MU, PNE["k_loss"], c.M20.f_blasius)
M_eff = PNE["capsule_mass_g"] * 1e-3 + rho * Ac * L
F0 = c.DP_PA * Ac - PNE["friction_N"]
k = Ac * rho * (f * L / D + PNE["k_loss"]) / 2.0
t_cf = m.transit_time(M_eff, F0, k, L)
t_rk = m.transit_time_rk4(M_eff, F0, k, L, 1e-3)
add("transit", "one-way transit time", "acosh closed form", "RK4, step 1 ms",
    "numerical integration in place of the closed solution", "same model, exact vs numerical",
    t_rk - t_cf)
V["transit_cf"], V["transit_rk"] = t_cf, t_rk

# 3. mass flux: mean-density route against the isothermal compressible route
G_c = m.compressible_flux(c.P0 + dp_net, c.P0, L, D, f, PNE["T_K"], c.M_AIR * 1e-3, c.R, PNE["k_loss"])
add("flux_identity", "mass flux in the line", "rho(mean p) u", "isothermal compressible G",
    "none: the two are the same algebra, (p1+p2)/2 times (p1-p2)", "consistency",
    G_c / (rho * u) - 1.0)

# 4. choked flux: closed form against rho* a*
O, CYL = c.ORI, c.CYL
gam = CYL["gamma_N2"]
p0 = O["p_supply_bar_abs"] * bar
Gf = m.choked_flux(p0, O["T_K"], c.M_N2 * 1e-3, gam, c.R)
Ts = 2 * O["T_K"] / (gam + 1)
ps = p0 * (2 / (gam + 1)) ** (gam / (gam - 1))
Gs = ps * c.M_N2 * 1e-3 / (c.R * Ts) * math.sqrt(gam * c.R * Ts / (c.M_N2 * 1e-3))
add("choked", "choked mass flux", "closed form with the (2/(g+1)) power", "rho* a* from T*, p*",
    "the throat state is built first and then multiplied", "consistency", Gs / Gf - 1.0)

# 5. snatch factor: closed form against numerical integration of the rope
dst = c.ROPE["stretch_mm"] * 1e-3
vh = c.ROPE["hoist_speed_m_min"][1] / 60.0
om = math.sqrt(g / dst)
s, sd, t, dt = dst, vh, 0.0, 1e-5
smax = s
while t < 0.5:
    a = om * om * (dst - s)
    sd += a * dt
    s += sd * dt
    smax = max(smax, s)
    t += dt
add("snatch", "dynamic factor at 2 m/min", "1 + v/sqrt(g delta)", "semi-implicit Euler, 10 us",
    "numerical integration of the rope equation", "same model, exact vs numerical",
    smax / dst - m.snatch_factor(vh, g, dst))

# 6. water: closed form against RK4 in depth
M_ = c.CH44M
mass = dict(zip(c.LOAD["names"], c.LOAD["mass_kg"]))["yoke"]
Venv = M_["yoke_l_m"] * M_["yoke_w_m"] * M_["yoke_h_m"]
A_f = M_["yoke_l_m"] * M_["yoke_w_m"]
kf, vt = m.water_params(mass, Venv, A_f, c.WDROP["C_d"], c.WDROP["rho_w"], g)
v0 = math.sqrt(2 * g * 5.0)
g_eff = g * (1 - c.WDROP["rho_w"] * Venv / mass)
vc = m.speed_in_water(v0, kf, vt, c.CH22["core_top_depth_m"])
vr = m.speed_in_water_rk4(v0, kf, vt, c.CH22["core_top_depth_m"], g_eff, 2e-3)
add("water", "speed at core top", "closed form in v squared", "RK4 in depth, 2 mm",
    "numerical integration of v dv/dz", "same model, exact vs numerical", vr - vc)

# 7. room: constant release, closed form against RK4 (tau very long)
Rm = c.ROOM
y0 = c.COMP_AIR["O2"] / sum(c.COMP_AIR.values())
Qv = Rm["V_m3"] * Rm["ach_per_h"] / 3600.0
Qg = 0.03
cf = m.room_o2_time(y0, Qv, Qg, Rm["V_m3"], 120.0)
ymin, tmin = m.room_o2_decaying(y0, Rm["V_m3"], Qv, Qg, 1e9, 120.0, 0.05)
# ymin is the value at the end because y falls monotonically
add("room", "O2 fraction after 120 s", "closed form, constant Qg", "RK4 with the decaying-release code at tau -> infinity",
    "numerical integration of the balance", "same model, exact vs numerical", ymin - cf)

# 8. receiver: closed form against pressure stepping
SUP = c.SUP
Q = 70.0 / 60000.0
Vr = SUP["receiver_m3"] + SUP["pipe_m3"]
p = (SUP["p_gauge_bar"] * bar + c.P0)
pend = SUP["p_min_actuator_gauge_bar"] * bar + c.P0
tt, dts = 0.0, 0.5
while p > pend:
    p -= c.P0 * Q / Vr * dts
    tt += dts
tcf = m.receiver_time_s(Vr, SUP["p_gauge_bar"], SUP["p_min_actuator_gauge_bar"], 70.0 * 1000 / 1000.0, c.P0)
add("receiver", "time from 7 to 4.5 bar(g) at 70 L/min", "V dp/(p_ref Q)", "stepping the pressure, 0.5 s",
    "step-by-step integration", "same model, exact vs numerical", tt - tcf)

# 9. purge: exact exponential against many small dilution steps, and cycling in the limit r -> 1
Vs = c.PUR["V_system_L"]
Ct = c.PUR["O2_target"]
C0 = c.PUR["O2_start"]
N = m.purge_flow(C0, Vs, Vs * math.log(C0 / Ct))
steps = 20000
dV = Vs * math.log(C0 / Ct) / steps
Cn = C0
for _ in range(steps):
    Cn *= (1 - dV / Vs)
add("purge", "O2 fraction after 7.96 L of purge", "C0 exp(-gas/V)", "20000 small dilutions (1 - dV/V)",
    "discrete dilution in place of the continuous one", "same model, exact vs numerical", Cn / N - 1.0)
r1 = 1.0 + 1e-6
add("purge_limit", "cycling efficiency ln r/(r-1) as r -> 1", "ln r/(r-1)", "1 (flow-through)",
    "none: the cycling model contains flow-through as a limit", "consistency",
    math.log(r1) / (r1 - 1.0) - 1.0)

# 10. demand: shares add to 100 %, sum rebuilt by hand
items = m.demand_items(c.CONS, SUP["p_gauge_bar"], c.P0, c.SHOT_FREE_L)
Qu = sum(q for _, q in items)
hand = (48 * 0.25 * 30 / 60 + 24 * 1.5 * 4 / 60) * ((7.0e5 + c.P0) / c.P0) + 10 * 5 + 100 * 0.05 + c.SHOT_FREE_L * 6 / 60
add("demand", "free-air use", "demand_items summed", "the same terms written out once more",
    "nothing: a re-run of the arithmetic", "re-run", hand - Qu)

# 11. pressure of a full chamber and cylinder: ideal gas against NIST densities
N2 = c.NIST["N2_mol_L"]
RT = c.R * c.NIST["T_K"]
add("nist17", "amount of N2 at 17 bar", "p/(RT)", "NIST density", "ideal gas against evaluated data", "independent",
    100 * (17e5 / RT / 1e3 / N2["p17"] - 1))
add("nist200", "amount of N2 at 200 bar", "p/(RT)", "NIST density", "ideal gas against evaluated data", "independent",
    100 * (200e5 / RT / 1e3 / N2["p200"] - 1))
add("gamma", "heat capacity ratio of N2", "1.4", "NIST cp/cv at 1 bar", "a rounded constant against evaluated data", "independent",
    100 * (c.CYL["gamma_N2"] / c.NIST["gamma_1bar"]["N2"] - 1))

# 12. hole in a compressed-air pipe: our choked flow against the printed table of the DOE sourcebook
q16 = m.hole_free_flow(100 * 6894.757 + 101325.0, 25.4 / 16, 1.0, c.T0, c.M_AIR * 1e-3, 1.4, c.R, c.P0) * 6e4 / 28.316847
add("doe_hole", "flow of a 1/16 inch hole at 100 psi", "choked flow, Cd 1", "6.5 cfm printed in the DOE sourcebook",
    "another author's table, probably from the same relation", "consistency", 100 * (q16 / 6.5 - 1))

# 13. puzzle: mean drain flow against separate openings
import l_a_puzzle as pz
tb = pz.ring(pz.BASE)["t"]
te = pz.events(pz.BASE)
add("weekend", "hours from 7 to 4.5 bar(g)", "closed form with the mean drain flow", "each opening of the drain on its own",
    "the drain opens in steps, not evenly", "same model, exact vs numerical", te - tb)

UNITS = {"nist17": "%", "nist200": "%", "gamma": "%", "doe_hole": "%", "weekend": "h", "n2_density": "%", "transit": "s", "flux_identity": "relative", "choked": "relative",
         "snatch": "factor", "water": "m/s", "room": "fraction", "receiver": "s", "purge": "relative",
         "purge_limit": "relative", "demand": "L/min"}
V["receiver_cf"] = tcf
V["n2_rho_ideal_mg_cm3"] = rho_id * 1e3
rep = Report()
rep.line("Chapter 56 checks: what each pair of routes differs by")
for key, what, a, b, differs, indep, val in rows:
    rep.line(f"{key}: {val:+.3e} {UNITS[key]}  [{indep}]")
if __name__ == "__main__":
    rep.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch56", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"values": V, "units": UNITS, "rows": [list(x[:6]) + [x[6]] for x in rows]}, fh, indent=1, ensure_ascii=False)
