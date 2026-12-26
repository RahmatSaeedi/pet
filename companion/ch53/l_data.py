"""Lessons h-*: a production lot's data, clock error and decay correction, a
hash-chained log, genealogy tracing and the backup interval (A-1046, tag c)."""
import math

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

r = Report()
T12 = data.half_life("F-18")            # seconds, ENSDF via the book's data file
lam = math.log(2.0) / T12
D = c.DS
r.kv("F-18 half-life (book data)", T12 / 60.0, ".4f", "min")
r.kv("decay constant", lam * 60.0, ".6e", "1/min")
r.line()
r.line("a wrong clock changes the decay-corrected activity")
for dt in (0.5, 1.0, 2.0, 5.0):
    e = m.decay_correction_error(T12, dt * 60.0)
    r.line(f"clock error {dt:4.1f} min: relative error {e*100:.4f} % ; of {D['eob_activity_GBq']:.1f} GBq = {e*D['eob_activity_GBq']:.4f} GBq")
e2 = m.decay_correction_error(T12, D["clock_error_min"] * 60.0)
r.kv("first-order estimate ln2 dt / T", math.log(2) * D["clock_error_min"] * 60.0 / T12, ".6f")
r.kv("exact 1 - exp(-ln2 dt/T)", e2, ".6f")
r.line()
r.line("activity balance of an invented lot (all times from EOB)")
A0 = D["eob_activity_GBq"]
y = 0.60
t_cal = 55.0
A_prod = A0 * y * math.exp(-lam * t_cal * 60.0)
r.kv("EOB activity", A0, ".2f", "GBq")
r.kv("decay-corrected yield (assumed)", y, ".2f")
r.kv("product at calibration time (55 min)", A_prod, ".4f", "GBq")
times = [70.0, 85.0, 100.0, 115.0, 130.0, 145.0]
share = [0.28, 0.22, 0.18, 0.14, 0.10, 0.08]       # fractions of the product at t_cal
acts = [A_prod * s * math.exp(-lam * (t - t_cal) * 60.0) for s, t in zip(share, times)]
r.table(["dose", "time (min)", "share", "A at dispensing"], [[i + 1, times[i], share[i], acts[i]] for i in range(6)],
        ["d", ".0f", ".2f", ".4f"], [5, 11, 6, 16])
back = [a * math.exp(lam * (t - t_cal) * 60.0) for a, t in zip(acts, times)]
r.kv("sum of shares", sum(share), ".2f")
r.kv("sum of doses decayed back to t_cal", sum(back), ".4f", "GBq")
r.kv("balance (product - sum) / product", (A_prod - sum(back)) / A_prod, ".2e")
r.line("planted: dose 4 recorded with the dispensing clock 2 min early")
bad = [a * math.exp(-lam * 0.0) for a in acts]
back_bad = list(back)
back_bad[3] = acts[3] * math.exp(lam * ((times[3] - 2.0) - t_cal) * 60.0)
r.kv("sum with the wrong time on dose 4", sum(back_bad), ".4f", "GBq")
r.kv("apparent shortfall", (A_prod - sum(back_bad)) / A_prod, ".4e")
r.kv("expected, share_4 x error", share[3] * e2, ".4e")
r.line("smallest single-dose clock error that a balance tolerance can see")
rows = []
for tol_, k_ in ((0.01, 3), (0.01, 0), (0.01, 5), (0.02, 3)):
    eps_ = tol_ / share[k_]
    rows.append([tol_, k_ + 1, share[k_], eps_, -math.log(1.0 - eps_) / (lam * 60.0)])
r.table(["tol", "dose", "share", "eps needed", "clock (min)"], rows,
        [".2f", "d", ".2f", ".4f", ".2f"], [6, 5, 6, 11, 11])
r.line()
r.line("hash chain of an audit log: 8 records, first 12 hex digits")
recs = [f"{i+1}|dispense|dose {i+1}|{acts[min(i,5)]:.3f} GBq" for i in range(8)]
h = m.chain_hash(recs)
for i, x in enumerate(h):
    r.line(f"  {i+1}  {x[:12]}")
recs2 = list(recs)
recs2[2] = recs2[2].replace("dose 3", "dose 9")
h2 = m.chain_hash(recs2)
first = next(i for i in range(8) if h[i] != h2[i]) + 1
nbad = sum(1 for i in range(8) if h[i] != h2[i])
r.kv("record 3 altered: first differing link", first, "d")
r.kv("links that differ (3 .. 8)", nbad, "d")
r.line()
r.line("genealogy of an invented lot: raw lots -> runs -> batches -> vials -> doses")
edges = {
    "WL1": ["RUN1", "RUN2"], "WL2": ["RUN3"], "KIT1": ["B1", "B2", "B3"], "KIT2": ["B4"],
    "RUN1": ["B1"], "RUN2": ["B2", "B3"], "RUN3": ["B4"],
    "B1": ["V1", "V2"], "B2": ["V3", "V4", "V5"], "B3": ["V6"], "B4": ["V7", "V8"],
    "V1": ["S_a"], "V2": ["S_a"], "V3": ["S_b"], "V4": ["S_b"], "V5": ["S_c"],
    "V6": ["S_c"], "V7": ["S_d"], "V8": ["S_d"],
}
inv = m.invert(edges)
for start in ("WL1", "KIT1", "KIT2"):
    f = m.trace_forward(edges, start)
    vials = sorted(x for x in f if x.startswith("V"))
    sites = sorted(x for x in f if x.startswith("S_"))
    r.line(f"forward from {start}: {len(f)} nodes, vials {len(vials)}, sites {','.join(sites)}")
b = m.trace_forward(inv, "V6")
r.line("backward from V6: " + ", ".join(sorted(b)))
bs = {v: set(m.trace_forward(inv, v)) for v in ("V1", "V5", "V6")}
r.line("backward from V5: " + ", ".join(sorted(bs["V5"])))
r.line("backward from V1: " + ", ".join(sorted(bs["V1"])))
r.line("common upstream of V5 and V6: " + ", ".join(sorted(bs["V5"] & bs["V6"])))
r.line("common upstream of V1, V5, V6: " + ", ".join(sorted(bs["V1"] & bs["V5"] & bs["V6"])))
n_v = len([x for x in edges if x.startswith("V")])
for start in ("WL1", "WL2", "KIT1", "KIT2"):
    fv = [x for x in m.trace_forward(edges, start) if x.startswith("V")]
    r.line("share of the %d vials reached from %s: %.3f" % (n_v, start, len(fv) / n_v))
orph = [v for v in edges if v.startswith("V") and not m.trace_forward(inv, v)]
r.line("vials with no upstream record (orphans): %s" % (",".join(orph) or "none"))
r.line()
r.line("backup interval: records lost at a failure that is uniform in time")
tb = D["backup_interval_h"]
bpd = 2.0
rec = D["records_per_batch"]
r.kv("backup interval", tb, ".0f", "h")
r.kv("batches per day (assumed)", bpd, ".1f")
r.kv("records per batch (A-1046)", rec, "d")
r.kv("records created per day", bpd * rec, ".0f")
r.kv("worst-case records at risk", bpd * rec * tb / 24.0, ".0f")
r.kv("mean records at risk", bpd * rec * tb / 24.0 / 2, ".0f")
r.save(c.out("l_data"))
c.publish(ds_err_2min=e2, ds_shortfall=(A_prod - sum(back_bad)) / A_prod, ds_prod=A_prod, ds_expect=share[3] * e2)
