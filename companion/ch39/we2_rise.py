"""WE 39-2 (A): effective stack height from a Briggs-type rise (A-764)."""
import chain as ch
import common as c
from common import Report, m

g = c.reg("stack.geometry")
b = c.reg("stack.briggs")
F = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                    g["exit_temperature_K"], g["ambient_temperature_K"])
r = Report()
r.kv("g v d^2/4", 9.80665 * g["exit_velocity_m_s"] * g["stack_diameter_m"] ** 2 / 4.0, ".4f")
r.kv("(Ts - Ta)/Ts", (g["exit_temperature_K"] - g["ambient_temperature_K"]) / g["exit_temperature_K"], ".5f")
r.kv("buoyancy flux F", F, ".4f", "m4/s3")
r.kv("F^(1/3)", F ** (1 / 3), ".4f")
r.kv("F^(5/8)", F ** 0.625, ".4f")
r.kv("x* = 14 F^(5/8)", b["xstar_coeff"] * F ** 0.625, ".3f", "m")
r.kv("x_f = 3.5 x*", b["xfinal_over_xstar"] * b["xstar_coeff"] * F ** 0.625, ".2f", "m")
rows = []
for cls in "CDEF":
    u10, p = ch.met(cls)
    u = m.power_law_wind(u10, g["stack_height_m"], p)
    db = m.briggs_rise(F, u, 300.0, b["buoyant_coeff"], b["xstar_coeff"], b["xfinal_over_xstar"])
    dm = m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u, b["momentum_coeff"])
    rows.append([cls, u, db, dm, g["stack_height_m"] + db + dm])
r.line()
r.table(["class", "u m/s", "dh buoy", "dh mom", "H eff m"], rows, ["s", ".3f", ".3f", ".3f", ".2f"])
c.save(r, "we2_rise")
