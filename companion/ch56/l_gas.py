r"""Lessons e-ideal, e-flow, e-purge, e-room (target and process gases).
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_gas.py"""
import math
import common as c
import model as m
from homayoun.report import Report

CYL, CH29 = c.CYL, c.CH29
bar = 1.0e5

# ------------------------------------------------------------- e-ideal
r = Report()
r.line("Target chamber (Chapter 29 gas_chamber) and the cylinder behind it")
# [start: chamber]
Vch = (math.pi / 4.0 * (CH29["diameter_mm"] * 1e-3) ** 2
       * CH29["length_cm"] * 1e-2)
p_fill = CH29["fill_bar"] * bar
n_ch = m.moles_ideal(p_fill, Vch, CH29["t_cold_K"], c.R)
V_free_ch = Vch * p_fill / c.P0 * 1000.0
Vw = CYL["water_L"] * 1e-3
rows = []
for Z in CYL["Z_grid"]:
    n_full = m.moles_ideal(CYL["fill_bar_abs"] * bar, Vw, c.T0, c.R, Z)
    n_cut = m.moles_ideal(CYL["cutoff_bar_abs"] * bar, Vw, c.T0, c.R, Z)
    n_dead = m.moles_ideal(p_fill, CYL["dead_L"] * 1e-3, c.T0, c.R)
    fills = (n_full - n_cut) / (n_ch + n_dead)
    rows.append([Z, n_full, n_full * c.R * c.T0 / c.P0 * 1000.0, fills])
# [end: chamber]
r.kv("chamber volume", Vch * 1e6, ".2f", "cm3")
r.kv("fill pressure (absolute, U-556)", CH29["fill_bar"], ".1f", "bar")
r.kv("amount of gas n", n_ch, ".5f", "mol")
r.kv("mass of nitrogen", n_ch * c.M_N2, ".4f", "g")
r.kv("free-air volume of one fill", V_free_ch, ".3f", "L")
rho_id = m.density_ideal(c.P0, 293.15, c.M_N2 * 1e-3, c.R) * 1e-3
r.kv("ideal-gas density at 1 atm, 293.15 K", rho_id * 1e3, ".5f", "mg/cm3")
r.kv("NIST-based density (Chapter 29, tag b)", c.CH29_RHO["value"] * 1e3, ".5f", "mg/cm3")
r.kv("difference ideal vs table", 100 * (rho_id / c.CH29_RHO["value"] - 1), ".3f", "%")
r.line()
r.table(["Z", "n mol", "free-air L", "fills"], rows, [".2f", ".1f", ".0f", ".0f"])
r.line()
N2 = c.NIST["N2_mol_L"]
for tag_, pb, rho_n in (("N2 at 17 bar", 17, N2["p17"]), ("N2 at 200 bar", 200, N2["p200"]), ("He at 200 bar", 200, c.NIST["He_mol_L"]["p200"])):
    r.kv(f"Z of {tag_} from NIST density", pb * bar / (rho_n * 1e3 * c.R * c.T0), ".4f")
usable = (N2["p200"] - N2["p25"]) * CYL["water_L"]
per_fill = N2["p17"] * (Vch * 1e3 + CYL["dead_L"])
r.kv("usable gas with NIST densities", usable, ".1f", "mol")
r.kv("fills per cylinder with NIST densities", usable / per_fill, ".0f")
r.kv("fills per cylinder at Z = 1", rows[1][3], ".0f")
r.kv("days of use at 2 fills a day", rows[1][3] / 2.0, ".0f")
if __name__ == "__main__":
    r.save(c.out("l_ideal"))

# ------------------------------------------------------------- e-flow
r = Report()
r.line("Choked flow through a small hole (A-1108)")
O = c.ORI
A_h = math.pi / 4.0 * (O["d_mm"] * 1e-3) ** 2
# [start: choked]
G_ch = m.choked_flux(O["p_supply_bar_abs"] * bar, O["T_K"], c.M_N2 * 1e-3,
                     CYL["gamma_N2"], c.R)
mdot = O["Cd"] * A_h * G_ch
Q_free = mdot / (c.M_N2 * 1e-3) * c.R * c.T0 / c.P0 * 1000.0 * 60.0
t_fill = n_ch * c.M_N2 * 1e-3 / mdot
# [end: choked]
r.kv("hole area", A_h * 1e6, ".4f", "mm2")
r.kv("critical pressure ratio N2", m.critical_ratio(CYL["gamma_N2"]), ".4f")
r.kv("critical pressure ratio He", m.critical_ratio(CYL["gamma_He"]), ".4f")
r.kv("downstream limit for choking", m.critical_ratio(CYL["gamma_N2"]) * O["p_supply_bar_abs"], ".2f", "bar")
r.kv("mass flux at throat", G_ch, ".1f", "kg/(m2 s)")
r.kv("mass flow", mdot * 1000, ".5f", "g/s")
r.kv("free-air flow", Q_free, ".3f", "L/min")
r.kv("fill time if choked all the way", t_fill, ".2f", "s")
r.kv("chamber pressure at which choking ends", m.critical_ratio(CYL["gamma_N2"]) * O["p_supply_bar_abs"], ".2f", "bar")
r.kv("chamber pressure wanted", CH29["fill_bar"], ".1f", "bar")
G_he = m.choked_flux(O["p_supply_bar_abs"] * bar, O["T_K"], c.M_HE * 1e-3, CYL["gamma_He"], c.R)
r.kv("helium / nitrogen mass flux", G_he / G_ch, ".4f")
r.kv("helium / nitrogen VOLUME flux", (G_he / (c.M_HE)) / (G_ch / c.M_N2), ".4f")
# the room-release hole of A-1110
Rm = c.ROOM
A_r = math.pi / 4.0 * (Rm["leak_hole_mm"] * 1e-3) ** 2
G_r = m.choked_flux(Rm["leak_p_bar_abs"] * bar, c.T0, c.M_N2 * 1e-3, CYL["gamma_N2"], c.R)
Q_leak = O["Cd"] * A_r * G_r / (c.M_N2 * 1e-3) * c.R * c.T0 / c.P0 * 1000.0 * 60.0
r.line()
r.kv("3 mm hole at 50 bar: free-air flow", Q_leak, ".0f", "L/min")
r.kv("same hole, flow as m3/s", Q_leak / 60000.0, ".4f", "m3/s")
r.kv("scaling with area (d=0.5 to 3 mm)", (3.0 / 0.5) ** 2, ".0f")
if __name__ == "__main__":
    r.save(c.out("l_flow"))
Q_LEAK = Q_leak

# ------------------------------------------------------------- e-purge
r = Report()
r.line("Purging the chamber and line of air (A-1109): flowing against cycling")
P = c.PUR
V = P["V_system_L"]
C0, Ct = P["O2_start"], P["O2_target"]
# [start: purge]
N_flow = V * math.log(C0 / Ct)        # litres of purge gas, flow-through
rows = []
for pc in P["p_cycle_bar_abs"]:
    rr = pc * bar / c.P0
    k = m.cycles_needed(C0, Ct, rr)
    used = k * V * (rr - 1.0)         # free-air litres, k fills and vents
    rows.append([pc, rr, k, used, m.purge_cycles(C0, rr, k)])
# [end: purge]
r.kv("system volume V", V, ".2f", "L")
r.kv("dilution needed C0/C", C0 / Ct, ".1f")
r.kv("ln(C0/C)", math.log(C0 / Ct), ".4f")
r.kv("flow-through: volumes of gas", math.log(C0 / Ct), ".3f", "x V")
r.kv("flow-through: litres", N_flow, ".3f", "L")
r.kv("flow-through: minutes at 2 L/min", N_flow / P["flow_L_min"], ".2f", "min")
r.line()
r.table(["p bar", "r", "cycles", "gas L", "C after"], rows, [".1f", ".3f", "d", ".2f", ".2e"])
r.line()
for row in rows:
    rr, k = row[1], row[2]
    eff = math.log(rr) / (rr - 1.0)
    r.kv(f"ln r/(r-1) at r = {rr:.3f}", eff, ".4f", "per V of gas")
r.kv("flow-through, per V of gas", 1.0, ".4f")
r.kv("one fill to 17 bar leaves", m.purge_cycles(C0, 17 * bar / c.P0, 1), ".4f")
r.kv("two fills to 17 bar leave", m.purge_cycles(C0, 17 * bar / c.P0, 2), ".3e")
if __name__ == "__main__":
    r.save(c.out("l_purge"))

# ------------------------------------------------------------- e-room
r = Report()
r.line("Oxygen in a room after a nitrogen release (A-1110; ventilation is ours)")
Rm = c.ROOM
V_r = Rm["V_m3"]
Qv = V_r * Rm["ach_per_h"] / 3600.0
y0 = c.COMP_AIR["O2"] / sum(c.COMP_AIR.values())
Qg = Q_LEAK / 60000.0
# [start: room]
y_ss = m.room_o2_steady(y0, Qv, Qg)                   # unlimited source
tau_c = m.tank_tau(CYL["water_L"] * 1e-3, A_r, O["Cd"], CYL["gamma_N2"],
                   c.M_N2 * 1e-3, c.T0, c.R)
V_rel = (m.moles_ideal(CYL["fill_bar_abs"] * bar, CYL["water_L"] * 1e-3,
                       c.T0, c.R) * c.R * c.T0 / c.P0)
y_min_nov = y0 * math.exp(-V_rel / V_r)   # inventory-limited, no ventilation
Qg_cyl = Qg * CYL["fill_bar_abs"] / Rm["leak_p_bar_abs"]   # hole at 200 bar
ymin_v, tmin_v = m.room_o2_decaying(y0, V_r, Qv, Qg_cyl, tau_c, 600.0)
# [end: room]
r.kv("room volume", V_r, ".0f", "m3")
r.kv("ventilation Qv", Qv, ".4f", "m3/s")
r.kv("initial release Qg (3 mm at 50 bar)", Qg, ".4f", "m3/s")
r.kv("Qg / Qv", Qg / Qv, ".3f")
r.kv("starting O2 fraction (renormalised)", y0, ".5f")
r.kv("steady O2 if the source were unlimited", y_ss, ".5f")
r.kv("cylinder emptying time constant", tau_c, ".1f", "s")
r.kv("initial release from the cylinder (3 mm at 200 bar)", Qg_cyl, ".4f", "m3/s")
r.kv("release integral Qg0 tau", Qg_cyl * tau_c, ".2f", "m3")
r.kv("gas in a full cylinder (free air)", V_rel, ".2f", "m3")
r.kv("release / room volume", V_rel / V_r, ".4f")
r.kv("inventory-limited, no ventilation: O2", y_min_nov, ".5f")
r.kv("same, with ventilation (RK4): lowest O2", ymin_v, ".5f")
r.kv("time of the lowest value", tmin_v, ".1f", "s")
r.kv("ventilated minus unventilated minimum", ymin_v - y_min_nov, ".5f")
r.kv("instant release, then mixing: y0 V/(V+Vrel)", y0 * V_r / (V_r + V_rel), ".5f")
r.line()
rows = []
for tt in (10, 30, 60, 120, 300):
    rows.append([tt, m.room_o2_time(y0, Qv, Qg, V_r, tt), m.room_o2_nov(y0, Qg, V_r, tt)])
r.table(["t s", "unlimited", "no vent"], rows, ["d", ".4f", ".4f"])
r.line()
r.kv("0.5 mm hole, unlimited source: steady O2", m.room_o2_steady(y0, Qv, Q_free / 60000.0), ".5f")
if __name__ == "__main__":
    r.save(c.out("l_room"))
