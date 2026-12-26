"""Lesson h-timeline: what happens, and what must still be running, after the loss of off-site power."""
import re

import common as c
import model as m
from homayoun.report import Report

r = Report()
# Chapter 37's printed timeline (companion/ch37/expected/l_sbo.txt); NOT published keys,
# except the flow reversal time, which is the key lof.flywheel_10MW.reversal_s.
txt = open(c.ROOT + "/companion/ch37/expected/l_sbo.txt", encoding="utf-8").read()
t_trip = float(re.search(r"flow trip \(85 %\) at \.+ ([0-9.]+) s", txt).group(1))
t_15 = float(re.search(r"flow reaches 15 % at \.+ ([0-9.]+) s", txt).group(1))
t_rev = c.read_key(37, "lof.flywheel_10MW.reversal_s")
# the same file also prints the pool heat-up rate and the decay power at 1 h; read them the same way
pool_1h = float(re.search(r"pool heat-up rate at 1 h \.+ ([0-9.]+) K/h", txt).group(1))
decay_1h_kw = float(re.search(r"decay power at 1 h \.+ ([0-9.]+) kW", txt).group(1))
P_FULL_KW = 10000.0        # the 10 MW the published pool key is stated for
d = c.DSL
# [start: solve]
loads = c.all_loads()
P1, _, S1 = m.load_totals(loads, (1,))
P12, _, _ = m.load_totals(loads, (1, 2))
P123, _, _ = m.load_totals(loads, (1, 2, 3))
t_dg = d["t_start_s"]
e_batt = P1 / c.UPS["eta_inv"] * c.UPS["autonomy_h"]
fuel = P123 * c.TML["fuel_h"] * d["sfc_L_per_kWh"]
# [end: solve]
r.line("events after the loss of the pump supply (Chapter 37 timeline)")
r.table(["event", "time s", "who must have power"],
        [["flow reaches the trip level", t_trip, "protection (class 1)"],
         ["diesel on the bus (assumed)", t_dg, "class 2 starts"],
         ["flow at 15 %", t_15, "class 1, 2"],
         ["core flow passes zero", t_rev, "class 1, 2"],
         ["one hour", 3600.0, "class 1, 2, (3)"]],
        ["s", ".1f", "s"], [32, 8, 22])
r.line()
r.kv("class 1 power", P1, ".1f", "kW")
r.kv("class 1+2 power", P12, ".1f", "kW")
r.kv("class 1+2+3 power", P123, ".1f", "kW")
r.kv("energy the UPS battery must hold (2 h)", e_batt, ".1f", "kWh")
r.kv("class 1 rides on the UPS until the diesel is on the bus", t_dg, ".0f", "s")
r.kv("battery energy used before the diesel takes over", P1 / c.UPS["eta_inv"] * t_dg / 3600.0, ".3f", "kWh")
r.kv("share of the 2 h battery energy used in that time", t_dg / 3600.0 / c.UPS["autonomy_h"] * 100, ".2f", "%")
r.kv("fuel for 24 h (classes 1-3)", fuel, ".0f", "L")
pool_full = c.read_key(37, "sink.pool_heating_rate_10MW_K_h")
r.kv("pool heat-up if nothing cools it, 10 MW", pool_full, ".1f", "K/h")
r.kv("decay power at 1 h (Chapter 37 printed line)", decay_1h_kw, ".1f", "kW")
r.kv("decay power as a fraction of 10 MW", decay_1h_kw / P_FULL_KW * 100, ".3f", "%")
r.kv("full-power figure scaled by that fraction", pool_full * decay_1h_kw / P_FULL_KW, ".4f", "K/h")
r.kv("pool heat-up rate at 1 h (Chapter 37 printed line)", pool_1h, ".3f", "K/h")
r.kv("full-power figure / 1 h figure (looseness of the bound)", pool_full / pool_1h, ".1f", "x")
r.line()
r.line("hand figures of the lesson, recomputed here (D-013)")
ac_ids = ("it_comms", "scanner", "cyc_control")        # AC loads that sit behind the UPS
P_ac = sum(L["P_kW"] * L["df"] for L in loads if L["id"] in ac_ids)
P_dc = P1 - P_ac
e_split = P_ac / c.UPS["eta_inv"] * c.UPS["autonomy_h"] + P_dc * c.UPS["autonomy_h"]
r.kv("class 1, AC part behind the UPS", P_ac, ".1f", "kW")
r.kv("class 1, DC part", P_dc, ".1f", "kW")
r.kv("battery energy, DC part not through inverter", e_split, ".1f", "kWh")
r.kv("single-number estimate / split count", e_batt / e_split, ".4f")
r.kv("excess of the single number", (e_batt / e_split - 1) * 100, ".2f", "%")
fuel12 = P12 * c.TML["fuel_h"] * d["sfc_L_per_kWh"]
r.kv("fuel for 24 h, classes 1-2 only", fuel12, ".0f", "L")
r.kv("saving against classes 1-3", (1 - fuel12 / fuel) * 100, ".1f", "%")
r.save(c.out("l_timeline"))
