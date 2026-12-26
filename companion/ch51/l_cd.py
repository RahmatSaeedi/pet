"""Lessons c-conf, c-leak, d-orifice, d-network, d-mix, d-airlock, d-stack: one program, one output each."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

H, SE, OP = c.R("hall"), c.R("stored_energy"), c.R("opening")
from homayoun import data
_sat = data.reg("water22.nist_saturation")       # Chapter 22, NIST (IAPWS-95), read by name
_i = int(np.argmin(np.abs(np.array(_sat["T_C"]) - SE["T_boil_C"])))
HFG = _sat["h_v"][_i] - _sat["h_l"][_i]          # kJ/kg at the table point nearest 100 C
NET, MX, WX = c.R("network"), c.R("mixing"), c.R("weather")

# ---- c-conf: stored energy ------------------------------------------------
r = Report()
x_loop = m.flash_fraction(SE["T_loop_C"], SE["T_boil_C"], SE["cp_water_kJ_kgK"], HFG)
x_pool = m.flash_fraction(SE["T_pool_C"], SE["T_boil_C"], SE["cp_water_kJ_kgK"], HFG)
e_loop = m.flash_energy_density(SE["mass_loop_kg"], SE["T_loop_C"], SE["T_boil_C"], SE["cp_water_kJ_kgK"], SE["V_analogue_m3"])
dP_loop = m.dry_air_pressure_rise(e_loop * 1e3 * SE["V_analogue_m3"], SE["V_analogue_m3"], SE["gamma_air"])
E_10kPa = 10e3 * H["volume_m3"] / (SE["gamma_air"] - 1.0)
E_core_10MW_10s = 10e6 * 10.0
dP_10MW_10s = m.dry_air_pressure_rise(E_core_10MW_10s, H["volume_m3"], SE["gamma_air"])
r.kv("latent heat, Chapter 22 table at %.3f C" % _sat["T_C"][_i], HFG, ".2f", "kJ/kg")
r.kv("flash fraction, hot loop 300 C", x_loop, ".4f")
r.kv("flash fraction, pool 40 C", x_pool, ".4f")
r.kv("sensible energy above boiling, loop, per building volume", e_loop, ".3f", "kJ/m3")
r.kv("dry-air pressure equivalent of that energy", dP_loop, ".1f", "Pa")
r.kv("energy that raises the hall by 10 kPa (dry air)", E_10kPa / 1e6, ".3f", "MJ")
r.kv("10 MW for 10 s into the hall as heat", E_core_10MW_10s / 1e6, ".1f", "MJ")
r.kv("dry-air pressure rise of that heat in the hall", dP_10MW_10s, ".1f", "Pa")
r.save(c.out("l_c_conf"))
c.publish(x_loop=x_loop, x_pool=x_pool, e_loop_kJ_m3=e_loop, dP_loop_dry=dP_loop, E_10kPa_MJ=E_10kPa / 1e6,
          dP_10MW_10s=dP_10MW_10s)

# ---- c-leak ---------------------------------------------------------------
r = Report()
n = H["leak_exponent"]
Cc = m.leak_coefficient(H["Q_ref_m3_h"], H["dP_ref_Pa"], n)
Qex = m.leak_Q(Cc, H["dP_example_Pa"], n)
lam_h = Qex / H["volume_m3"]
frac_day = 1.0 - math.exp(-24.0 * lam_h)
comp_pct = H["containment_comparator_pct_per_day"] / 100.0
lam_comp_h = -math.log(1.0 - comp_pct) / 24.0
dP_set = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
Q_set = np.array([m.leak_Q(Cc, x, n) for x in dP_set])
rng = np.random.default_rng(51)
Q_noisy = Q_set * np.exp(rng.normal(0.0, 0.03, size=5))
Cfit, nfit = m.fit_power_law(dP_set, Q_noisy)
r.kv("coefficient C = Q_ref / dP_ref^n", Cc, ".5f", "m3/h/Pa^n")
r.kv("Q at 20 Pa", Qex, ".3f", "m3/h")
r.kv("fractional rate Q/V at 20 Pa", lam_h, ".5f", "1/h")
r.kv("fraction leaving in 24 h at constant 20 Pa", frac_day, ".5f")
r.kv("pressure-retaining comparator (0.1 % per day) as rate", lam_comp_h, ".4e", "1/h")
r.kv("ratio of the two rates", lam_h / lam_comp_h, ".0f")
r.line()
for a, b, cc in zip(dP_set, Q_set, Q_noisy):
    r.line(f"dP {a:5.1f} Pa   Q exact {b:9.3f}   Q 'measured' {cc:9.3f} m3/h")
r.kv("fitted exponent n (true 0.65)", nfit, ".4f")
r.kv("fitted C", Cfit, ".5f")
r.kv("Q(20 Pa) from the fit", m.leak_Q(Cfit, 20.0, nfit), ".3f", "m3/h")
r.save(c.out("l_c_leak"))
c.publish(leak_C=Cc, leak_Q20=Qex, leak_lam20=lam_h, leak_frac_day=frac_day, leak_ratio=lam_h / lam_comp_h,
          leak_nfit=nfit, leak_Q20fit=m.leak_Q(Cfit, 20.0, nfit))

# ---- d-orifice -------------------------------------------------------------
r = Report()
Q1 = m.orifice_Q(OP["gap_area_m2"], OP["dP_gap_Pa"], OP["Cd"], OP["rho_air_kg_m3"])
v1 = math.sqrt(2 * OP["dP_gap_Pa"] / OP["rho_air_kg_m3"])
r.kv("jet speed sqrt(2 dP / rho) at 15 Pa", v1, ".4f", "m/s")
r.kv("Q = Cd A v for the 0.02 m2 gap", Q1, ".5f", "m3/s")
r.kv("same, in m3/h", Q1 * 3600, ".2f", "m3/h")
r.kv("same gap at 7.5 Pa (half the pressure)", m.orifice_Q(OP["gap_area_m2"], 7.5, OP["Cd"], OP["rho_air_kg_m3"]), ".5f", "m3/s")
r.kv("pressure needed for twice the flow", 4 * OP["dP_gap_Pa"], ".1f", "Pa")
r.kv("pressure of the gap flow in mm of water (1 Pa = 0.10197 mm)", OP["dP_gap_Pa"] * 0.10197, ".3f", "mm H2O")
r.save(c.out("l_d_orifice"))
c.publish(orif_v=v1, orif_Q=Q1)

# ---- d-network -------------------------------------------------------------
r = Report()
p, f, res = m.solve_cascade(NET, OP["Cd"], OP["rho_air_kg_m3"])
r.kv("pressure, corridor", p[0], ".4f", "Pa")
r.kv("pressure, laboratory", p[1], ".4f", "Pa")
r.kv("pressure, hot cell", p[2], ".4f", "Pa")
r.kv("flow corridor -> lab", f["cl"], ".5f", "m3/s")
r.kv("flow lab -> cell", f["lh"], ".5f", "m3/s")
r.kv("flow corridor -> outside", f["c0"], ".5f", "m3/s")
r.kv("flow lab -> outside (negative = inward)", f["l0"], ".5f", "m3/s")
r.kv("flow cell -> outside (negative = inward)", f["h0"], ".5f", "m3/s")
r.kv("largest residual of the three balances", max(abs(x) for x in res), ".2e", "m3/s")
# cell extract doubled
net2 = dict(NET); net2["extract_cell_m3_s"] = 2 * NET["extract_cell_m3_s"]
p2, f2, _ = m.solve_cascade(net2, OP["Cd"], OP["rho_air_kg_m3"])
r.kv("cell pressure with cell extraction doubled", p2[2], ".4f", "Pa")
r.kv("lab pressure with cell extraction doubled", p2[1], ".4f", "Pa")
# supply fan fails (supply to zero)
net3 = dict(NET); net3["supply_corridor_m3_s"] = 0.02
p3, f3, _ = m.solve_cascade(net3, OP["Cd"], OP["rho_air_kg_m3"])
r.kv("pressures with supply cut to 0.02 m3/s: corridor", p3[0], ".4f", "Pa")
r.kv("   lab", p3[1], ".4f", "Pa")
r.kv("   cell", p3[2], ".4f", "Pa")
r.kv("   flow cell -> outside", f3["h0"], ".5f", "m3/s")
net4 = dict(NET); net4["A_cell_out_m2"] = 2 * NET["A_cell_out_m2"]
p4, f4, _ = m.solve_cascade(net4, OP["Cd"], OP["rho_air_kg_m3"])
r.kv("cell leak area doubled: cell pressure", p4[2], ".4f", "Pa")
r.kv("   lab pressure", p4[1], ".4f", "Pa")
r.kv("   inflow from the lab", f4["lh"], ".5f", "m3/s")
r.kv("   inflow from outside", -f4["h0"], ".5f", "m3/s")
r.save(c.out("l_d_network"))
c.publish(net_pc=p[0], net_pl=p[1], net_ph=p[2], net_qcl=f["cl"], net_qlh=f["lh"], net_ph_double=p2[2], net_pl_double=p2[1],
          net_ph_lowsupply=p3[2], net_pl_lowsupply=p3[1], net_pc_lowsupply=p3[0], net_qh0_low=f3["h0"])

# ---- d-mix -----------------------------------------------------------------
r = Report()
V, ach, S = MX["room_volume_m3"], MX["ach_per_h"], MX["source_Bq_s"]
ns = ach / 3600.0
Ceq = S / (V * ns)
tau = 1.0 / ns
t_half = math.log(2) / ns
t99 = math.log(100.0) / ns
r.kv("n = ACH / 3600", ns, ".6f", "1/s")
r.kv("time constant tau = 1/n", tau, ".1f", "s")
r.kv("equilibrium concentration S/(V n)", Ceq, ".2f", "Bq/m3")
r.kv("time to half of equilibrium", t_half, ".2f", "s")
r.kv("time to 99 % of equilibrium", t99, ".2f", "s")
r.kv("ACH for 99 % in 60 s", 3600.0 * math.log(100.0) / 60.0, ".2f", "1/h")
for tt in (60.0, 150.0, 300.0, 600.0):
    r.line(f"C({tt:5.0f} s)/C_eq = {1 - math.exp(-ns*tt):.5f}")
# decay of an initial concentration, source off
Cinit = Ceq
r.kv("after source stops: time for C/C0 = 1e-3", math.log(1e3) / ns, ".2f", "s")
# two-room / imperfect mixing: effective flow fraction k
kmix = 0.5
r.kv("with mixing factor 0.5 the equilibrium concentration", S / (V * ns * kmix), ".2f", "Bq/m3")
r.save(c.out("l_d_mix"))
c.publish(mix_ns=ns, mix_Ceq=Ceq, mix_tau=tau, mix_t99=t99)

# ---- d-airlock -------------------------------------------------------------
r = Report()
v_ex = m.door_exchange_velocity(OP["door_height_m"], OP["dT_door_K"], OP["T_air_K"])
Q_ex = v_ex * OP["door_area_m2"]
Q_gap = m.orifice_Q(OP["gap_area_m2"], OP["dP_gap_Pa"], OP["Cd"], OP["rho_air_kg_m3"])
r.kv("reduced gravity g dT/T", 9.80665 * OP["dT_door_K"] / OP["T_air_K"], ".5f", "m/s2")
r.kv("velocity sqrt(g H dT/T)", v_ex, ".4f", "m/s")
r.kv("flow needed through an open 2 m2 door at that speed", Q_ex, ".4f", "m3/s")
r.kv("same, in m3/h", Q_ex * 3600, ".1f", "m3/h")
r.kv("flow of the closed-door gap (lesson d-orifice)", Q_gap * 3600, ".1f", "m3/h")
r.kv("ratio open-door requirement / closed-gap flow", Q_ex / Q_gap, ".2f")
r.kv("pressure that drives that speed through the door (Cd = 1)", 0.5 * 1.2 * v_ex ** 2, ".4f", "Pa")
gp = 9.80665 * OP["dT_door_K"] / OP["T_air_K"]
Qx = OP["Cd"] * OP["door_area_m2"] / 3.0 * math.sqrt(gp * OP["door_height_m"])
r.kv("two-way exchange per direction (Cd A / 3) sqrt(g' H)", Qx, ".4f", "m3/s")
r.kv("same, in m3/h", Qx * 3600, ".1f", "m3/h")
r.kv("ratio exchange (one direction) / closed-gap flow", Qx / Q_gap, ".3f")
r.kv("time for the exchange to replace the 120 m3 room volume once", 120.0 / Qx, ".1f", "s")
r.kv("velocity scale for dT = 12 K", m.door_exchange_velocity(OP["door_height_m"], 12.0, OP["T_air_K"]), ".4f", "m/s")
r.save(c.out("l_d_airlock"))
c.publish(door_v=v_ex, door_Q=Q_ex, door_ratio=Q_ex / Q_gap, door_Qx=Qx)

# ---- d-stack ---------------------------------------------------------------
r = Report()
dps = m.stack_pressure(WX["height_m"], WX["T_in_K"], WX["T_out_K"])
dpw = m.wind_pressure(WX["wind_m_s"], WX["Cp_wind"])
r.kv("outside air density at 5 C (1.2 x 293.15/278.15)", 1.2 * 293.15 / 278.15, ".4f", "kg/m3")
r.kv("stack difference over the full 12 m height", dps, ".4f", "Pa")
r.kv("same, relative to the neutral plane at mid-height (half)", dps / 2, ".4f", "Pa")
r.kv("wind pressure on the windward face 0.5 rho Cp u^2", dpw, ".4f", "Pa")
r.kv("ratio wind / stack(full height)", dpw / dps, ".3f")
r.kv("wind speed at which wind pressure equals the stack difference", math.sqrt(2 * dps / (WX["Cp_wind"] * 1.2)), ".3f", "m/s")
r.kv("corridor-to-lab cascade step of lesson d-network", p[0] - p[1], ".4f", "Pa")
r.save(c.out("l_d_stack"))
c.publish(stack_dp=dps, wind_dp=dpw)
