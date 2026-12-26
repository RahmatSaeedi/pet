"""WE 51-2: three-room cascade with a different supply and extract (A-1019, tag c)."""
import common as c
import model as m
from homayoun.report import Report

W, NET, OP = c.R("we51"), c.R("network"), c.R("opening")
net = dict(NET)
net["supply_corridor_m3_s"] = W["net_supply_m3_s"]
net["extract_lab_m3_s"] = W["net_extract_lab_m3_s"]
net["extract_cell_m3_s"] = W["net_extract_cell_m3_s"]
r = Report()
# [start: solve]
p, f, res = m.solve_cascade(net, OP["Cd"], OP["rho_air_kg_m3"])
# second start vector: a re-run of the same solver, not a different method
p_b, f_b, _ = m.solve_cascade(net, OP["Cd"], OP["rho_air_kg_m3"],
                              x0=(0.5, -1.0, -3.0))
net_lost = dict(net)
net_lost["extract_cell_m3_s"] = 0.0
p_l, f_l, _ = m.solve_cascade(net_lost, OP["Cd"], OP["rho_air_kg_m3"],
                              x0=(0.5, -1.0, -3.0))
# [end: solve]
ext = net["extract_lab_m3_s"] + net["extract_cell_m3_s"]
r.kv("supply to the corridor", net["supply_corridor_m3_s"], ".3f", "m3/s")
r.kv("sum of mechanical extracts", ext, ".3f", "m3/s")
r.kv("net leakage to outside (supply - extract)", net["supply_corridor_m3_s"] - ext, ".3f", "m3/s")
r.kv("pressure, corridor", p[0], ".4f", "Pa")
r.kv("pressure, laboratory", p[1], ".4f", "Pa")
r.kv("pressure, hot cell", p[2], ".4f", "Pa")
r.kv("flow corridor -> lab", f["cl"], ".5f", "m3/s")
r.kv("flow lab -> cell", f["lh"], ".5f", "m3/s")
r.kv("flow cell -> outside (negative = inward)", f["h0"], ".5f", "m3/s")
r.kv("largest residual of the three balances", max(abs(x) for x in res), ".2e", "m3/s")
r.kv("cell pressure, second start vector", p_b[2], ".6f", "Pa")
r.kv("difference between the two starts", max(abs(p[i] - p_b[i]) for i in range(3)), ".2e", "Pa")
r.kv("cell pressure, cell extract lost", p_l[2], ".4f", "Pa")
r.kv("lab pressure, cell extract lost", p_l[1], ".4f", "Pa")
r.kv("flow cell -> outside, cell extract lost", f_l["h0"], ".5f", "m3/s")
r.kv("flow lab -> cell, cell extract lost", f_l["lh"], ".5f", "m3/s")
r.save(c.out("we2"))
c.publish(we2_pc=p[0], we2_pl=p[1], we2_ph=p[2], we2_ph_b=p_b[2], we2_ph_lost=p_l[2], we2_res=max(abs(x) for x in res), we2_leak=f["c0"] + f["l0"] + f["h0"], we2_leak_in=net["supply_corridor_m3_s"] - ext)
