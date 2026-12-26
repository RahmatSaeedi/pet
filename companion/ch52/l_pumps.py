"""Lesson e-load (second part): the two pump powers built from Chapter 22 and HRR."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
p22 = c.pump22()
# [start: solve]
hyd, shaft, elec = m.pump_motor_kW(c.FLOW_M3H, p22["head_m"],
                                   p22["efficiency"], c.MOT["eta_motor"])
dec_kW = c.decay_power_table()["1 h"]
q = m.decay_pump_flow_m3h(dec_kW, c.MOT["dT_decay_K"])
hyd2, sh2, el2 = m.pump_motor_kW(q, c.MOT["head_decay_m"],
                                 c.MOT["eta_pump_decay"], c.MOT["eta_motor"])
# [end: solve]
r.line("primary flow, lumped as one pump")
r.kv("flow (HRR, tag b)", c.FLOW_M3H, ".0f", "m3/h")
r.kv("head (Ch 22, tag c)", p22["head_m"], ".1f", "m")
r.kv("hydraulic power", hyd, ".2f", "kW")
r.kv("shaft power", shaft, ".2f", "kW")
r.kv("motor electrical input", elec, ".2f", "kW")
r.line()
r.line("decay-heat circulation pump at 1 h")
r.kv("decay power at 1 h (Ch 22 table)", dec_kW, ".1f", "kW")
r.kv("flow for a 5 K rise", q, ".2f", "m3/h")
r.kv("hydraulic power", hyd2 * 1e3, ".1f", "W")
r.kv("motor electrical input", el2, ".3f", "kW")
r.kv("share of primary pump power", el2 / elec * 100, ".2f", "%")
r.save(c.out("l_pumps"))
