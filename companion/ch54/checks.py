r"""Chapter 54 checks: the rows of the validation table, computed on UNROUNDED
values (D-945), each with what DIFFERS between the two routes and one of the
four labels.  Also the sensitivity numbers that lessons quote.  Writes
expected/checks.json.  Raw strings only (D-964)."""
import json
import math
import os

import common as c
import model as m
import zone

ROWS = []
V = {}


def row(what, a, b, differs, label, unit=""):
    ROWS.append({"what": what, "a": a, "b": b, "diff": abs(a - b) / abs(a),
                 "differs": differs, "label": label, "unit": unit})


# 1. conduction: erfc against finite differences
a_w = c.ALPHA_WALL
for x in (0.05,):
    e = m.erfc_temp(x, 3600.0, a_w, 20.0, 800.0)
    n = m.slab_const_face(a_w, 0.6, x, 3600.0, 20.0, 800.0)
    row("temperature 50 mm into a slab after 1 h, face held at 800 C",
        e, n, "closed-form erfc solution against explicit finite "
        "differences (120 cells, r = 1/6)", "same_num", "C")

# 2. layer descent: closed form against the zone model
tcl = m.layer_time_closed(c.ALPHA, c.A_RPH, c.H_RPH, c.SMOKE["z_tenable_m"], c.RHO_A, c.SMOKE["c_plume"],
                          c.SMOKE["convective_fraction"])
grow = dict(alpha=c.ALPHA, Q_max=None)
tnu = zone.time_to(zone.run(c.room(), grow, t_end=100.0, dt=0.1, trace=True)["rows"], c.SMOKE["z_tenable_m"])
row("time for the smoke layer to reach 2.0 m (fast growth)", tcl, tnu,
    "separable equation without expansion against the two-layer model with it", "same_trunc", "s")

# 3. base pressures of the zone model against Chapter 51
cold = zone.run(c.room(fan=c.FAN), dict(alpha=0.0, Q_max=0.0), t_end=1.0, dt=0.5)
row("room pressure before the fire", c.P51[1], cold["p"],
    "Chapter 51's three-room solution against this chapter's one-room balance with the same gaps", "consistency", "Pa")

# 3b. energy: heat given to the gas against heat found in the gas that left and that stayed
x = zone.run(c.room(fan=c.FAN), c.SMALL, t_end=300.0, dt=0.1, trace=True)
given = sum(c.SHARE * a["Q"] * 0.1 for a in x["rows"])
row("heat given to the gas in 300 s against heat that left with it plus heat still in the layer", given,
    x["excess"] * c.OPEN["cp_air_kJ_kgK"], "fire power summed against rho cp (T - T_a) of the gas that left and of the layer",
    "consistency", "kJ")

# 4. heat detector: constant gas temperature, exact exponential vs stepping
q = 800.0
dtg = m.ceiling_dt(q, c.H_RPH, c.DET["r_m"], c.PLUME["CT_near"],
                   c.PLUME["CT_far"], c.PLUME["rH_T"])
u = m.ceiling_u(q, c.H_RPH, c.DET["r_m"], c.PLUME["Cu_near"],
                c.PLUME["Cu_far"], c.PLUME["rH_u"])
tau = c.DET["RTI"] / math.sqrt(u)
t_exact = -tau * math.log(1.0 - c.ACT_DT / dtg)
td, t, dt = 0.0, 0.0, 0.05
while td < c.ACT_DT:
    td += dt * (dtg - td) / tau
    t += dt
row("time for a detector element to reach 48 K in a steady 800 kW jet",
    t_exact, t, "closed-form first-order response against 0.05 s steps",
    "same_num", "s")
V["chk.tau"], V["chk.t_exact"], V["chk.dtg"] = tau, t_exact, dtg

# 5. gas: ln against stepping the mixing equation
y0, y1, n = c.GAS["O2_amb_pct"], c.GAS["O2_target_pct"], 200000
x, y = 0.0, y0
dx = 0.4007 * 1.2 / n
while y > y1:
    y -= y * dx
    x += dx
row("agent volume per room volume to reach 14 % oxygen (vented)",
    m.agent_ratio_vented(y0, y1), x, "analytic logarithm against 200000 "
    "small additions to the mixing equation", "same_num", "")

# 6. NIST closed-room test: share of the fire power that the measured pressure asks for
L = json.load(open(os.path.join(c.ROOT, "companion", "ch54", "expected", "values.json"), encoding="utf-8"))
V["chk.shares"] = sorted(L[f"nist.{n}.{s}"] for n in (1, 2, 7, 8, 13) for s in ("s1", "s2"))
row("share of the fire power left in the gas", c.SHARE, L["nist.8.s2"],
    "the share taken from a guide against the share that the measured peak pressure of a closed test room asks for", "independent", "")

# 7. plume coefficient against the dimensional form
row("coefficient of the plume flow", c.SMOKE["c_plume"], L["layer.c_from_form"],
    "rounded coefficient in kW, m, kg/s against the dimensional form with g, rho, cp, T", "rerun", "")

# 8. plume forms meet
H = c.H_RPH
near = c.PLUME["CT_near"] * 400.0 ** (2.0 / 3.0) / H ** (5.0 / 3.0)
far = c.PLUME["CT_far"] * (400.0 / (c.PLUME["rH_T"] * H)) ** (2.0 / 3.0) / H
row("ceiling-jet rise at the switch radius, 400 kW", near, far,
    "the near-axis form against the far form at the radius where they "
    "should meet", "consistency", "K")

# 9. re-run of Chapter 47's key
m47 = __import__("homayoun.chapters", fromlist=["load"]).load(47, "model")
FW = c.data.reg("gt.firewater")
RF = c.data.reg("gt.rainfall")
dur = FW["duration_min"]
dep = m47.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], dur) \
    * dur / 60.0
base = m47.retention_volume(FW["flow_L_min"], dur, dep, FW["catchment_m2"],
                            FW["runoff_C"], FW["spill_m3"],
                            FW["freeboard_fraction"])["design"]
row("Chapter 47 retention volume, regenerated here", c.k47(
    "firewater.retention_design_m3"), base, "published key against the "
    "same function called with the same inputs", "rerun", "m3")

# 10. sprinkler head count against a Monte Carlo of grid positions? no:
# the open-radius closed form against a direct scan of the cone
rad = m.open_radius(c.Q_ACT, H, c.ACT_DT, c.PLUME["CT_far"])
r_scan = 0.0
while m.ceiling_dt(c.Q_ACT, H, r_scan + 0.001, c.PLUME["CT_near"],
                   c.PLUME["CT_far"], c.PLUME["rH_T"]) >= c.ACT_DT:
    r_scan += 0.001
row("radius where the ceiling-jet rise falls to 48 K (922 kW)", rad, r_scan,
    "inverted power law against stepping outward 1 mm at a time",
    "same_num", "m")

V["chk.n"] = len(ROWS)
if __name__ == "__main__":
    path = os.path.join(c.ROOT, "companion", "ch54", "expected",
                        "checks.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"rows": ROWS, "values": V}, fh, indent=1,
                  ensure_ascii=False)
        fh.write(chr(10))
    for rw in ROWS:
        print(f"{rw['label']:11s} {rw['a']:.6g} {rw['b']:.6g} "
              f"{rw['diff']:.2e}")
