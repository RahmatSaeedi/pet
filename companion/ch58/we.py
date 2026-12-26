r"""Worked examples 58-1 ... 58-6.  Each hand calculation in the text is checked here.
Raw strings only.  Run from the project root: python -X utf8 companion/ch58/we.py"""
import math
import common as c
import model as m
from homayoun.report import Report
import json
import os
from homayoun.report import ROOT

W = c.A("we_inputs")
RM = c.ROOMS
lam = c.LAM_F
VAL = json.load(open(os.path.join(ROOT, "companion", "ch58", "expected", "valid.json"), encoding="utf-8"))

# ------------------------------------------------------------------ WE 58-1
r = Report()
r.line("WE 58-1: room schedule after adding a second dispensing line (A-1620)")
# [start: we1]
names = list(RM["names"]) + [x[0] for x in W["extra_rooms"]]
roles = list(RM["role"]) + [x[1] for x in W["extra_rooms"]]
areas = list(RM["area_m2"]) + [x[2] for x in W["extra_rooms"]]


def totals(ach):
    A = Q = 0.0
    for role, a in zip(roles, areas):
        A += a
        Q += m.supply_flow_m3_s(a, RM["height_m"], ach[role])
    return A, Q


base_A = sum(RM["area_m2"])
base_Q = sum(m.supply_flow_m3_s(a, RM["height_m"], RM["ach_by_role"][ro])
             for ro, a in zip(RM["role"], RM["area_m2"]))
A1, Q1 = totals(RM["ach_by_role"])
ach2 = dict(RM["ach_by_role"])
ach2["B"] = W["ach_B_whatif"]
A2, Q2 = totals(ach2)
# [end: we1]
r.kv("base: area", base_A, ".1f", "m2")
r.kv("base: supply flow", base_Q, ".4f", "m3/s")
r.kv("added area", sum(x[2] for x in W["extra_rooms"]), ".1f", "m2")
r.kv("added flow, B ach 30", Q1 - base_Q, ".4f", "m3/s")
r.kv("new area", A1, ".1f", "m2")
r.kv("new supply flow, B ach 30", Q1, ".4f", "m3/s")
r.kv("area grows by", 100 * (A1 / base_A - 1), ".2f", "%")
r.kv("flow grows by", 100 * (Q1 / base_Q - 1), ".2f", "%")
r.kv("what-if: B ach", W["ach_B_whatif"], ".0f", "1/h")
r.kv("what-if: supply flow", Q2, ".4f", "m3/s")
r.kv("what-if: flow over the 30 ach flow", 100 * (Q2 / Q1 - 1), ".2f", "%")
r.kv("extra disp_room alone, ach 30", m.supply_flow_m3_s(18.0, 3.0, 30.0), ".4f", "m3/s")
r.save(c.out("we1"))
c.publish(we1_area=A1, we1_Q=Q1, we1_Q_whatif=Q2)

# ------------------------------------------------------------------ WE 58-2
r = Report()
r.line("WE 58-2: what a recovery and a hold cost, in activity (A-1620)")
# [start: we2]
t_rec = c.REC_S / 60.0
out = {}
for nm in ("F-18", "C-11", "Ga-68"):
    lm = c.lam(nm)
    out[nm] = [100 * (1 - m.surv(t_rec + h, lm)) for h in W["hold_min"]]
# [end: we2]
r.kv("recovery time, Chapter 51 key, tag m", c.REC_S, ".3f", "s")
r.kv("recovery time", t_rec, ".4f", "min")
r.table(["nuclide"] + [f"hold {h:.0f} min %" for h in W["hold_min"]],
        [[nm] + out[nm] for nm in out], ["s"] + [".3f"] * 3)
r.kv("fall to one tenth in the well-mixed room, V/Q = 2 min", 2 * math.log(10), ".1f", "min")
r.kv("F-18 first-order estimate, hold 15", 100 * lam * (t_rec + 15.0), ".3f", "%")
r.kv("F-18 exact, hold 15", out["F-18"][1], ".3f", "%")
r.kv("first order over exact - 1", 100 * (lam * (t_rec + 15.0) / (out["F-18"][1] / 100) - 1), ".2f", "%")
r.kv("recovery share of the 45 min case cost (F-18)", 100 * (1 - m.surv(t_rec, lam)) / (out["F-18"][2] / 100.0), ".2f", "%")
for h in (0.0, 15.0, 45.0):
    r.kv(f"minutes lost, hold {h:.0f}", t_rec + h, ".1f")
r.save(c.out("we2"))
c.publish(we2_F18_cost_hold15=out["F-18"][1])

# ------------------------------------------------------------------ WE 58-3
r = Report()
r.line("WE 58-3: pressure order with a sink airlock (A-1620)")
rooms, rank, cont, doors = W["casc_rooms"], W["casc_rank"], W["casc_contained"], W["casc_doors"]
# [start: we3]
edges = m.required_edges(rooms, rank, cont, doors)
bad = m.conflicts(edges)
lev0 = m.pressure_levels(rooms, edges)
doors2 = [d for d in doors if sorted(d) != sorted(bad[0])]
rooms2 = rooms + ["qc_sink"]
rank2, cont2 = rank + [0], cont + [0]
edges2 = [e for e in m.required_edges(rooms, rank, cont, doors2)]
edges2 += [("qc_micro", "qc_sink", "sink"), ("corridor", "qc_sink", "sink")]
lev = m.pressure_levels(rooms2, edges2)
# [end: we3]
r.line("Required 'above' relations (R1 clean above less clean;")
r.line("R2 contained room below its neighbour):")
for a, b, why in edges:
    r.line(f"  {a:<10} above {b:<10} ({why})")
r.kv("doors with opposite requirements", str(bad), "")
r.kv("levels without a sink", str(lev0), "")
r.line()
r.line("After replacing that door by a sink airlock:")
for n in rooms2:
    r.line(f"  {n:<10} level {lev[n]}")
step = W["step_Pa"]
nlev = max(lev.values()) + 1
r.kv("distinct levels", nlev, ".0f")
r.kv("span of the cascade (classroom step)", (nlev - 1) * step, ".1f", "Pa")
q1 = m.door_flow_m3_s(step, W["gap_m2"], W["Cd"], W["rho"])
r.kv("flow through one gap at one step", q1 * 1000.0, ".3f", "L/s")
r.line()
r.line("Doors that still exist, with their level difference and gap flow:")
tot_out = {n: 0.0 for n in rooms2}
tot_in = {n: 0.0 for n in rooms2}
alldoors = doors2 + [["qc_micro", "qc_sink"], ["corridor", "qc_sink"]]
for a, b in alldoors:
    d = lev[a] - lev[b]
    hi, lo = (a, b) if d >= 0 else (b, a)
    q = m.door_flow_m3_s(abs(d) * step, W["gap_m2"], W["Cd"], W["rho"]) if d else 0.0
    tot_out[hi] += q
    tot_in[lo] += q
    r.line(f"  {a:<10}-{b:<10} dlevel {d:+d}  {abs(d)*step:5.1f} Pa  {q*1000:6.2f} L/s")
r.line()
r.line("Net outflow a room's supply must exceed its extract by (out - in):")
for n in rooms2:
    r.line(f"  {n:<10} out {tot_out[n]*1000:6.2f}  in {tot_in[n]*1000:6.2f}  net {(tot_out[n]-tot_in[n])*1000:+7.2f} L/s")
net_dispatch = {n: tot_out[n] - tot_in[n] for n in rooms2}
net_sum = sum(net_dispatch.values())
r.kv("sum of all nets (must be zero)", net_sum * 1000.0, ".6f", "L/s")
r.save(c.out("we3"))
c.publish(we3_levels=nlev, we3_span_Pa=(nlev - 1) * step, we3_net_sum=net_sum)

# ------------------------------------------------------------------ WE 58-4
r = Report()
r.line("WE 58-4: QC instruments assigned to rooms (A-1155, A-1620)")
inst = dict((n, w) for n, w in c.LBG["instr"])
bd, af = c.LBG["bench_depth_m"], c.LBG["access_factor"]
avail = dict(zip(RM["names"], RM["area_m2"]))
# [start: we4]
rows = []
for room, items in W["qc_rooms"].items():
    width = sum(inst[i] for i in items)
    need = width * bd * af
    rows.append([room, len(items), width, need, avail[room],
        need / avail[room]])
# [end: we4]
r.table(["room", "items", "bench m", "need m2", "given m2", "need / given"], rows,
        ["s", ".0f", ".2f", ".2f", ".1f", ".3f"])
tot_need = sum(x[3] for x in rows)
r.kv("sum of needs", tot_need, ".2f", "m2")
r.kv("sum of the given areas", sum(x[4] for x in rows), ".1f", "m2")
r.kv("every instrument assigned once", sum(x[1] for x in rows) == len(inst), "")
r.kv("access factor", af, ".1f")
r.kv("access factor 2.0 instead: sum of needs", tot_need * 2.0 / af, ".2f", "m2")
r.save(c.out("we4"))
c.publish(we4_need_total=tot_need)

# ------------------------------------------------------------------ WE 58-5
r = Report()
r.line("WE 58-5: three modules against one QC station (A-1620)")
D3 = W["day3"]
q1, q2 = VAL["qc_makespan_1op"], VAL["qc_makespan_2op"]
# [start: we5]
b_mod = D3["modules"] / (D3["module_min"] + D3["turnaround_min"])
b_qc1, b_qc2 = 1.0 / q1, 1.0 / q2
runs = {}
for label, qcm, st in (("1 station, 26 min", q1, 1),
                       ("1 station, 22 min", q2, 1),
                       ("2 stations, 26 min", q1, 2)):
    runs[label] = m.batch_day(D3["batches"], D3["modules"], D3["module_min"],
                              D3["turnaround_min"], D3["dispense_min"], qcm,
                                  st)
# [end: we5]
r.kv("module bound", 1.0 / b_mod, ".2f", "min per batch")
r.kv("QC bound, 26 min", 1.0 / b_qc1, ".2f", "min per batch")
r.kv("QC bound, 22 min", 1.0 / b_qc2, ".2f", "min per batch")
r.kv("dispense bound", D3["dispense_min"], ".2f", "min per batch")
for label, rows in runs.items():
    r.line()
    r.line(label)
    r.table(["batch", "me", "ds", "qs", "qe", "QC queue"],
            [[x["i"], x["me"], x["ds"], x["qs"], x["qe"], x["qs"] - x["de"]] for x in rows],
            [".0f"] * 6)
    lat = [x["release"] - x["me"] for x in rows]
    r.kv("last release", rows[-1]["release"], ".0f", "min")
    r.kv("longest wait module end to release", max(lat), ".1f", "min")
    r.kv("mean decay cost of the wait", 100 * sum(1 - m.surv(l, lam) for l in lat) / len(lat), ".2f", "%")
    r.kv("QC busy share of the span", 100 * sum(x["qe"] - x["qs"] for x in rows) / (rows[-1]["qe"] * (2 if "2 stations" in label else 1)), ".1f", "%")
for st in (1, 2):
    x = m.batch_day(D3["batches"], 4, D3["module_min"], D3["turnaround_min"], D3["dispense_min"], q1, st)
    r.kv(f"four modules, {st} test line(s): last release, mean decay cost", f"{x[-1]['release']:.0f} min, {100 * sum(1 - m.surv(y['release'] - y['me'], lam) for y in x) / len(x):.1f} %")
r.save(c.out("we5"))
c.publish(we5_last_release_1st=runs["1 station, 26 min"][-1]["release"],
          we5_last_release_2st=runs["2 stations, 26 min"][-1]["release"])

# ------------------------------------------------------------------ WE 58-6
r = Report()
r.line("WE 58-6: a faster but weaker test (A-1156, A-1620)")
REL = c.REL
sA, tA = REL["s_detect"], REL["tau_min"]
sB, tB = W["test_b"]["s_detect"], W["test_b"]["tau_min"]
L = REL["loss_ratio"]
# [start: we6]
wA, wB = m.wait_cost(lam, tA), m.wait_cost(lam, tB)
p_cross = (wA - wB) / (L * (sA - sB))
def eloss(p, w, s):
    return w + (1.0 - s) * p * L
# [end: we6]
r.kv("test A: tau, s", f"{tA:.0f} min, {sA:.2f}", "")
r.kv("test B: tau, s", f"{tB:.0f} min, {sB:.2f}", "")
r.kv("wait cost A", 100 * wA, ".3f", "%")
r.kv("wait cost B", 100 * wB, ".3f", "%")
r.kv("crossover prior p", p_cross, ".3e")
rows = []
for p in (1e-4, 1e-3, p_cross, 1e-2):
    rows.append([p, eloss(p, wA, sA), eloss(p, wB, sB), p * L])
r.table(["p_bad", "E[A]", "E[B]", "E[release first]"], rows, [".3e", ".4f", ".4f", ".4f"])
r.kv("p* for A alone (wait vs release first)", m.breakeven_p(lam, tA, sA, L), ".3e")
r.kv("p* for B alone", m.breakeven_p(lam, tB, sB, L), ".3e")
r.save(c.out("we6"))
c.publish(we6_p_cross=p_cross)
