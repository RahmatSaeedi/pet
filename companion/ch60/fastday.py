r"""Second, independent route to the clinical day of Chapter 60: no event list.  Patients take rooms in order of
arrival, so one pass over the patients is enough:
    start = max(arrival, first free room);  ready = start + prep + inject + uptake;
    scan  = max(ready, first free scanner); the room is free again at scan + clean.
All days are computed side by side with numpy.  The random numbers are those of model.draw_day (same seed, same
day), so the result must agree with model.simulate_day patient by patient (checks.py).
The options change the FORM of the model (puzzle.py).  Raw strings only."""
import math

import numpy as np
from scipy.special import ndtr

_CACHE = {}
# McConnell et al. 2013: mean 25 min, 9 % longer than 35 min.  For a lognormal: 1.3408 s = ln(1.4) + s^2/2
MAYO_S = 1.3408 - math.sqrt(1.3408 ** 2 - 2 * math.log(1.4))


def draws(n, n_days, seed):
    """Standard variates (days x patients): lateness, show, overhead, acquisition; the order of model.draw_day.
    A tuple as seed gives one block of numbers for one random plan (own days for every plan, puzzle.py)."""
    key = (n, n_days, seed)
    if key not in _CACHE and isinstance(seed, tuple):
        for k in [k for k in _CACHE if isinstance(k[2], tuple)]:      # one plan at a time in memory
            del _CACHE[k]
        g = np.random.default_rng(list(seed))
        z = g.standard_normal((4, n_days, n))
        z[1] = g.random((n_days, n))
        _CACHE[key] = z
    if key not in _CACHE:
        z = np.empty((4, n_days, n))
        for d in range(n_days):
            g = np.random.default_rng([seed, d])
            z[0, d] = g.normal(0.0, 1.0, n)
            z[1, d] = g.random(n)
            z[2, d] = g.standard_normal(n)
            z[3, d] = g.standard_normal(n)
        _CACHE[key] = z
    return _CACHE[key]


def lognormal(mean, cv, z):
    """Lognormal values with the given mean and coefficient of variation, from standard normal z (array)."""
    s2 = math.log(1.0 + cv * cv)
    return mean * np.exp(math.sqrt(s2) * z - 0.5 * s2)


def days(P, rooms, n_days, seed, form=""):
    """Waits for a room (days x patients, minutes, nan = did not come) and the other times of the day."""
    ns, npd = P["n_scanners"], P["n_per_scanner"]
    n = ns * npd
    slot = P["interval"]
    z = draws(n, n_days, seed)
    lead = P["prep"] + P["inject"] + P["uptake"]
    s, k = np.repeat(np.arange(ns), npd), np.tile(np.arange(npd), ns)
    plan = k * slot + s * (slot / ns if P["stagger"] else 0.0) - lead
    late = P["lateness_sd"] * z[0]
    if form == "early":                      # may also come early, then waits for the own time without being counted
        arr = plan + late
    elif form == "longtail":                 # same mean lateness, exponential: a few come very late
        arr = plan - P["lateness_sd"] / math.sqrt(2 * math.pi) * np.log(np.clip(ndtr(z[0]), 1e-12, 1))
    elif form in ("clinic", "both", "bothacq"):          # Williams et al. 2014, before their change: 7.69 % late, 16.75 min on average;
        u = ndtr(z[0])      # the others are early and wait for their own time
        arr = plan + (P["lateness_sd"] > 0) * np.where(u > 1 - 0.0769, -16.75 * np.log(np.clip((1 - u) / 0.0769, 1e-12, 1)), 0.0)
    elif form == "random":                   # no timetable: the same number of patients, any moment of the same span
        u = ndtr(z[0])
        arr = plan.min() + u * (n * slot / ns)
    else:
        arr = plan + np.maximum(0.0, late)
    show = z[1] >= P["no_show"]
    arr = np.where(show, arr, np.inf)
    due = np.where(show, plan if form == "early" else -np.inf, np.inf)
    if form in ("mayo", "both"):               # scatter of the whole time: 9 % of scans longer than 1.4 x the mean
        dur = lognormal(P["acq"] + P["overhead"], math.sqrt(math.exp(MAYO_S ** 2) - 1), z[2])
    elif form in ("mayoacq", "bothacq"):       # the same relative scatter on the acquisition only
        dur = (lognormal(P["overhead"], P["overhead_cv"], z[2])
               + lognormal(P["acq"], math.sqrt(math.exp(MAYO_S ** 2) - 1), z[3]))
    elif form == "expo":                       # scan-room time with a much wider scatter (exponential, same mean)
        u = ndtr(z[2])
        dur = -(P["acq"] + P["overhead"]) * np.log(np.clip(u, 1e-12, 1))
    else:
        dur = (lognormal(P["overhead"], P["overhead_cv"], z[2])
               + P["acq"] * np.maximum(0.2, 1.0 + P["acq_cv"] * z[3]))
    if form == "double":                     # one scan in twenty takes twice as long
        dur = np.where((z[3] > 1.6449), 2.0 * dur, dur)
    order = np.argsort(arr, axis=1, kind="stable")
    arr, dur, due = (np.take_along_axis(np.broadcast_to(x, order.shape), order, 1) for x in (arr, dur, due))
    who = s[order]
    room = np.full((n_days, rooms), -np.inf)
    scn = np.full((n_days, ns), -np.inf)
    ix = np.arange(n_days)
    start, scan = np.empty_like(arr), np.empty_like(arr)
    for j in range(n):
        r = room.argmin(1)
        start[:, j] = np.maximum(arr[:, j], room[ix, r])
        ready = start[:, j] + lead
        q = who[:, j] if form == "own" else scn.argmin(1)     # own: a patient waits for the scanner of the booking
        scan[:, j] = np.maximum(ready, scn[ix, q])
        scn[ix, q] = scan[:, j] + dur[:, j]
        room[ix, r] = (ready if form == "release" else scan[:, j]) + P["clean"]   # release: waits elsewhere
    came = np.isfinite(arr)
    with np.errstate(invalid="ignore"):
        wait = np.where(came, start - np.maximum(arr, due), np.nan)
        up = np.where(came, scan - (start + P["prep"] + P["inject"]), np.nan)
    late_min = np.where(came, arr - (plan[order]), np.nan)
    return dict(wait=wait, uptake=up, late=late_min, start=start, scan=scan, dur=dur, came=came)


def summary(P, rooms, n_days, seed, form="", eps=1e-9):
    d = days(P, rooms, n_days, seed, form)
    w = np.nan_to_num(d["wait"], nan=0.0)
    c = (w > eps).sum(1)
    return dict(n=float(c.mean()), se=float(c.std(ddof=1) / math.sqrt(n_days)), days=float((c > 0).mean()),
                n5=float((w > 5.0).sum(1).mean()), minutes=float(w.sum(1).mean()),
                mean_of_waiters=float(w.sum() / max(1, c.sum())), longest=float(w.max(1).mean()))
