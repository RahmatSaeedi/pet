"""The chapter puzzle: a second, stronger exhaust fan for the laboratory, pushed into the duct of the old fans.
Each trial changes one thing. To play: change `new` or the duct constant k and run again."""
import common as c
import fans as fn
import model as m
from homayoun.report import Report

NET, SH, OP = c.R("network"), c.R("shared"), c.R("opening")
lab, cell, new, k = fn.base_fans(c.R)
r = Report()
r.kv("filter of the laboratory fan (fitted)", lab["a"], ".2f", "Pa s/m3")
r.kv("filter of the cell fan (fitted)", cell["a"], ".2f", "Pa s/m3")
wide = SH["wide_duct_share"]
sealed = dict(NET, A_cell_out_m2=NET["A_cell_out_m2"] * SH["seal_share"])
steady = dict(room="h", fixed=NET["extract_cell_m3_s"], a=0.0)
TRIALS = {
    "T0 before": (NET, [lab, cell], k),
    "T1 both changes": (NET, [lab, cell, new], k),
    "T2 new fan, its own duct": (NET, [lab, cell, dict(new, duct="own")], k),
    "T3 common duct, new fan draws elsewhere": (NET, [lab, cell, dict(new, room="x")], k),
    "T4 both, wider common duct": (NET, [lab, cell, new], k * wide),
    "T5 both, cell flow held at 0.06": (NET, [lab, steady, new], k),
    "T6 both, outer gap of the cell sealed": (sealed, [lab, cell, new], k),
    "T7 new fan draws from the corridor": (NET, [lab, cell, dict(new, room="c")], k),
    "T8 new fan draws from the cell": (NET, [lab, cell, dict(new, room="h")], k),
}
out = {}
r.line("p in Pa: corridor, lab, cell, common duct | flows in m3/s")
for name, (net, fans, kk) in TRIALS.items():
    p, q, f, pJ = fn.solve(net, fans, kk, OP["Cd"], OP["rho_air_kg_m3"])
    out[name[:2]] = (p, q, f, pJ)
    r.line(name)
    r.line(f"  p {p['c']:8.3f} {p['l']:8.3f} {p['h']:8.3f} | duct {pJ:7.2f} | lab-cell {p['l'] - p['h']:7.3f}")
    r.line("  fans " + " ".join(f"{x:7.4f}" for x in q) + f" | lab>cell {f['lh']:8.4f}")
    r.line(f"  corr>lab {f['cl']:7.4f}  cell>out {f['h0']:8.4f}  lab>out {f['l0']:8.4f}  corr>out {f['c0']:7.4f}")
p, q, f, pJ = out["T1"]
back, up, inn = -f["lh"], q[1], -f["h0"]
r.kv("T1: share of the cell air that goes to the laboratory", back / (back + up), ".4f")
r.kv("T1: cell balance, in minus out", inn - back - up, ".1e", "m3/s")
V = c.R("hotcell")["V_cell_m3"]
r.kv("T1: clearing time of the cell V/(back+up)", V / (back + up), ".1f", "s")
r.kv("T0: clearing time of the cell", V / (out["T0"][2]["lh"] - out["T0"][2]["h0"]), ".1f", "s")
# how strong must the new fan be?  scan its shut-off pressure
lo, hi = 200.0, SH["new_dp0_Pa"]
for _ in range(50):
    mid = 0.5 * (lo + hi)
    lh = fn.solve(NET, [lab, cell, dict(new, dp0=mid)], k)[2]["lh"]
    lo, hi = (mid, hi) if lh > 0 else (lo, mid)
r.kv("new-fan shut-off pressure at which lab>cell turns", 0.5 * (lo + hi), ".1f", "Pa")
r.save(c.out("l_a_puzzle"))
for t in out:
    p, q, f, pJ = out[t]
    c.publish(**{f"{t}_pc": p["c"], f"{t}_pl": p["l"], f"{t}_ph": p["h"], f"{t}_lh": f["lh"], f"{t}_h0": f["h0"], f"{t}_pJ": pJ,
                 f"{t}_qlab": q[0], f"{t}_qcell": q[1]})
c.publish(pz_share=back / (back + up), pz_dp0_turn=0.5 * (lo + hi))
