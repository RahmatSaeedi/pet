r"""Lessons c-little, c-erlang, c-des, c-sens: uptake rooms from Little's law, Erlang B, and a
discrete-event simulation of the clinical day with its sensitivities.  Every simulated mean prints the
standard error of that mean and the number of days (D-938)."""
import math

import numpy as np

import common as c
import model as m

N_DAYS = int(c.DES["n_days"])
SEED = int(c.DES["seed"])
P0 = c.base_params()
slot = P0["interval"]
hold = P0["prep"] + P0["inject"] + P0["uptake"] + P0["clean"]
ns = P0["n_scanners"]

# ---------------------------------------------------------------- Little and the deterministic schedule
r = c.Report()
# [start: little]
lam = ns / slot                      # arrivals per minute, two scanners
L = m.littles_L(lam, hold)           # mean rooms occupied
starts = [k * slot + s * slot / ns for s in range(ns)
          for k in range(P0["n_per_scanner"])]
peak_stag = m.peak_concurrent(starts, hold)
starts0 = [k * slot for s in range(ns) for k in range(P0["n_per_scanner"])]
peak_sync = m.peak_concurrent(starts0, hold)
# [end: little]
r.kv("room hold = prep+inject+uptake+clean", hold, ".0f", "min")
r.kv("arrival rate", lam * 60, ".4f", "per hour")
r.kv("Little: mean rooms L = lam W", L, ".3f")
r.kv("peak, staggered scanners", peak_stag, "d")
r.kv("peak, synchronous scanners", peak_sync, "d")
r.kv("hold / slot per scanner", hold / slot, ".3f")
r.kv("peak / mean", peak_stag / L, ".3f")
r.kv("IAEA 3 per scanner", c.IAEA_PLACES[0] * ns, "d", "rooms")
r.kv("IAEA 4 per scanner", c.IAEA_PLACES[1] * ns, "d", "rooms")
r.kv("Chapter 34 rooms", c.C34["rooms"], "d")
r.line()
r.line("hold time if the room also serves 15 min of recovery after a scan")
hold2 = hold + 15.0
r.kv("hold with recovery", hold2, ".0f", "min")
r.kv("Little mean rooms", m.littles_L(lam, hold2), ".3f")
r.kv("peak (staggered)", m.peak_concurrent(starts, hold2), "d")
c.save(r, "l_little")

# ---------------------------------------------------------------- Erlang B
r = c.Report()
a = lam * hold
r.kv("offered load a = lam W", a, ".4f", "Erlang")
rng = np.random.default_rng(SEED)
r.line()
# [start: erlang]
rows = []
for cc in range(3, 10):
    pb = m.erlang_b(a, cc)
    sim, se = m.loss_sim(lam, hold, cc, 1000000, rng)
    simx, sex = m.loss_sim(lam, hold, cc, 1000000, rng, exp_hold=True)
    rows.append((cc, pb, sim, se, simx, sex))
# [end: erlang]
r.table(["rooms", "Erlang B", "sim fixed", "se", "sim exp", "se"],
        [list(x) for x in rows], ["d", ".5f", ".5f", ".5f", ".5f", ".5f"])
r.line()
r.kv("arrivals per sim row", 1000000, "d")
r.kv("recursion check B(a,0)", m.erlang_b(a, 0), ".1f")
# the scheduled day in the same terms: share of arrivals that find all rooms busy
c.save(r, "l_erlang")

# ---------------------------------------------------------------- DES base sweep over rooms
r = c.Report()
rows = []
for R in c.DES["rooms_sweep"]:
    res = m.run_days(P0, R, N_DAYS, SEED)
    w, ws = m.mean_se(res["waited"])
    pk, _ = m.mean_se(res["peak"])
    o, os_ = m.mean_se(res["oow"])
    lt, lts = m.mean_se(res["late_min"])
    rows.append((R, w, ws, pk, o * 100, os_ * 100, lt, lts))
r.line(f"base case: {N_DAYS} simulated days, seed {SEED}, common random numbers")
r.table(["rooms", "waits/day", "se", "peak", "out-win %", "se %", "late min", "se"],
        [list(x) for x in rows], ["d", ".4f", ".4f", ".2f", ".2f", ".2f", ".2f", ".2f"])
base = m.run_days(P0, c.DES["rooms_base"], N_DAYS, SEED)
r.line()
r.kv("scanned per day (mean)", m.mean_se(base["scanned"])[0], ".3f")
r.kv("  se", m.mean_se(base["scanned"])[1], ".4f")
r.kv("mean uptake time (min)", m.mean_se(base["mean_up"])[0], ".3f")
r.kv("scanner busy share of 8 h", m.mean_se(base["util"])[0], ".4f")
r.kv("days ending after 8 h", m.mean_se(base["over"])[0], ".4f")
c.save(r, "l_des")

# ---------------------------------------------------------------- sensitivities (one input at a time)
r = c.Report()
r.line(f"rooms = {c.DES['rooms_base']}, {N_DAYS} days each, seed {SEED} (same random numbers)")


def row(label, **kw):
    P = c.base_params(**kw)
    res = m.run_days(P, c.DES["rooms_base"], N_DAYS, SEED)
    o, os_ = m.mean_se(res["oow"])
    lt, lts = m.mean_se(res["late_min"])
    mu, _ = m.mean_se(res["mean_up"])
    w, _ = m.mean_se(res["waited"])
    return (label, o * 100, os_ * 100, lt, lts, mu, w)


rows = [row("base")]
# [start: sens]
for iv in (48.0, 50.0):
    rows.append(row(f"interval {iv:.0f} min", interval=iv))
for sd in (0.0, 4.0, 16.0):
    rows.append(row(f"lateness sd {sd:.0f}", lateness_sd=sd))
for cv in (0.0, 0.15, 0.40):
    rows.append(row(f"overhead cv {cv:.2f}", overhead_cv=cv))
rows.append(row("no stagger", stagger=False))
rows.append(row("no-show 0", no_show=0.0))
rows.append(row("no-show 0.15", no_show=0.15))
# [end: sens]
r.table(["case", "out-win %", "se %", "late min", "se", "mean up", "waits/d"],
        [list(x) for x in rows], ["s", ".2f", ".2f", ".2f", ".2f", ".2f", ".4f"],
        widths=[18, 9, 6, 8, 6, 7, 7])
c.save(r, "l_sens")

# ---------------------------------------------------------------- bottleneck moves (long field of view)
r = c.Report()
r.line("hypothetical short acquisition: the bottleneck moves from scanner to rooms")
P_l = c.base_params(acq=c.LAF["acq_min"])
slot_l = P_l["acq"] + P_l["overhead"]
npd_l = int(math.floor(m.patients_per_scanner_day(c.DAY_H, c.AVAIL, slot_l)))
P_l["n_per_scanner"] = npd_l
P_l["interval"] = slot_l
rows = []
for R in (4, 6, 8, 10, 12):
    res = m.run_days(P_l, R, N_DAYS, SEED)
    w, ws = m.mean_se(res["waited"])
    o, os_ = m.mean_se(res["oow"])
    pk, _ = m.mean_se(res["peak"])
    rows.append((R, w, ws, pk, o * 100, os_ * 100))
r.kv("slot", slot_l, ".0f", "min")
r.kv("patients per scanner-day", npd_l, "d")
r.kv("Little mean rooms", m.littles_L(ns / slot_l, hold), ".3f")
r.kv("deterministic peak (staggered)", m.peak_concurrent(
    [k * slot_l + s * slot_l / ns for s in range(ns) for k in range(npd_l)], hold), "d")
r.table(["rooms", "waits/day", "se", "peak", "out-win %", "se %"],
        [list(x) for x in rows], ["d", ".4f", ".4f", ".2f", ".2f", ".2f"])
c.save(r, "l_bottleneck")
