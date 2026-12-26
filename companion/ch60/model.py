r"""Chapter 60 model: pure functions for the PET/CT suite.

Capacity and slots, Little's law, Erlang B, a discrete-event simulation of one clinical day, area
schedule, staffing, availability, flows, hot-lab inventory, services and accessibility arithmetic.
No input is typed here: every number arrives as an argument (the register group pet60 and the
rows of other chapters are read in common.py).  Raw strings for any LaTeX."""
from __future__ import annotations

import heapq
import math
from collections import deque

import numpy as np


# ------------------------------------------------------------------ capacity
def slot_min(acq_min: float, overhead_min: float) -> float:
    """One scanner slot: acquisition plus the part that is not acquisition."""
    return acq_min + overhead_min


def patients_per_scanner_day(day_h: float, availability: float, slot: float) -> float:
    """Real number of slots in the available part of the day."""
    return day_h * 60.0 * availability / slot


def booked_for_scanned(scanned: float, no_show: float) -> float:
    """Bookings needed so that, on average, `scanned` patients arrive."""
    return scanned / (1.0 - no_show)


# ------------------------------------------------------------------ Little and Erlang
def littles_L(lam: float, W: float) -> float:
    """L = lambda W: mean number in a system from arrival rate and mean stay."""
    return lam * W


def peak_concurrent(starts, hold: float) -> int:
    """Largest number of intervals [s, s+hold) alive at one time (deterministic schedule)."""
    ev = []
    for s in starts:
        ev.append((s, 1))
        ev.append((s + hold, -1))
    ev.sort(key=lambda e: (e[0], e[1]))
    cur = best = 0
    for _, d in ev:
        cur += d
        best = max(best, cur)
    return best


def erlang_b(a: float, c: int) -> float:
    """Blocking probability of c servers with offered load a Erlangs (stable recursion)."""
    b = 1.0
    for k in range(1, c + 1):
        b = a * b / (k + a * b)
    return b


def erlang_c(a: float, c: int) -> float:
    """Probability that an arrival has to wait when nobody leaves (M/M/c, a < c)."""
    b = erlang_b(a, c)
    return b / (1.0 - (a / c) * (1.0 - b))


def erlang_c_wait(a: float, c: int, hold: float) -> float:
    """Mean wait over ALL arrivals, same unit as hold."""
    return erlang_c(a, c) * hold / (c - a)


def loss_sim(lam: float, hold: float, c: int, n_arr: int, rng, exp_hold: bool = False, batches: int = 40):
    """Monte Carlo of the loss system: Poisson arrivals, c servers, blocked arrivals leave.
    The standard error comes from batch means, because blocking events of neighbouring arrivals are
    correlated and a binomial formula would understate it."""
    t = 0.0
    busy: list[float] = []
    flags = np.zeros(n_arr)
    gaps = rng.exponential(1.0 / lam, n_arr)
    holds = rng.exponential(hold, n_arr) if exp_hold else np.full(n_arr, hold)
    for i in range(n_arr):
        t += gaps[i]
        while busy and busy[0] <= t:
            heapq.heappop(busy)
        if len(busy) < c:
            heapq.heappush(busy, t + holds[i])
        else:
            flags[i] = 1.0
    bm = flags[: (n_arr // batches) * batches].reshape(batches, -1).mean(axis=1)
    return float(flags.mean()), float(bm.std(ddof=1) / math.sqrt(batches))


# ------------------------------------------------------------------ the clinical day (DES)
def lognormal_mean_cv(mean: float, cv: float, z):
    """Lognormal variate with the given mean and coefficient of variation from a standard normal z."""
    s2 = math.log(1.0 + cv * cv)
    return mean * math.exp(math.sqrt(s2) * z - 0.5 * s2)


def draw_day(P: dict, rng):
    """All random inputs of one day, drawn in a fixed order that does not depend on the room count
    (common random numbers across a sweep)."""
    n = P["n_scanners"] * P["n_per_scanner"]
    return {
        "late": rng.normal(0.0, P["lateness_sd"], n),
        "show": rng.random(n) >= P["no_show"],
        "zo": rng.standard_normal(n),
        "za": rng.standard_normal(n),
    }


def simulate_day(P: dict, R: dict, rooms: int, policy: str = "first"):
    """One clinical day by an event list.  Returns the day's observations.

    Entities are patients; resources are `rooms` uptake rooms and
    `n_scanners` scanners (pooled).
    Events: ARRIVE (wants a room), READY (uptake finished),
    ROOM_FREE (cleaned), SCAN_END."""
    ns, npd = P["n_scanners"], P["n_per_scanner"]
    slot = P.get("interval", P["acq"] + P["overhead"])
    off = slot / ns if P["stagger"] else 0.0
    lead = P["prep"] + P["inject"] + P["uptake"]
    pats = []
    for s in range(ns):
        for k in range(npd):
            i = s * npd + k
            if not R["show"][i]:
                continue
            plan_scan = k * slot + s * off
            plan_prep = plan_scan - lead
            arr = plan_prep + max(0.0, R["late"][i])
            oh = lognormal_mean_cv(P["overhead"], P["overhead_cv"], R["zo"][i])
            ac = P["acq"] * max(0.2, 1.0 + P["acq_cv"] * R["za"][i])
            pats.append({"arr": arr, "plan_scan": plan_scan, "dur": ac + oh})
    ev = []
    seq = 0
    for pid, p in enumerate(pats):
        heapq.heappush(ev, (p["arr"], seq, "ARR", pid)); seq += 1
    free_rooms, free_scn = rooms, ns
    # first-free policy: the lowest-numbered free room is used
    free_ids = list(range(rooms))
    room_of = {}
    last_room = [-1]
    room_use = [0] * rooms
    roomq, readyq = deque(), deque()
    busy_rooms = peak_rooms = 0
    room_area = 0.0
    last_t = min((p["arr"] for p in pats), default=0.0)
    t0 = last_t
    busy_scn_min = 0.0
    waits, uptakes, ends = [], [], []
    inj_time = {}

    def take_room(pid, now):
        nonlocal free_rooms, busy_rooms, peak_rooms, seq
        free_rooms -= 1
        if policy == "rotate":
            nxt = min(free_ids, key=lambda j: (j - last_room[0] - 1) % rooms)
            free_ids.remove(nxt)
            heapq.heapify(free_ids)
            rid = nxt
            last_room[0] = rid
        else:
            rid = heapq.heappop(free_ids)
        room_of[pid] = rid
        room_use[rid] += 1
        busy_rooms += 1
        peak_rooms = max(peak_rooms, busy_rooms)
        waits.append(now - pats[pid]["arr"])
        inj = now + P["prep"] + P["inject"]
        inj_time[pid] = inj
        heapq.heappush(ev, (inj + P["uptake"], seq, "READY", pid)); seq += 1

    def start_scans(now):
        nonlocal free_scn, seq
        while free_scn > 0 and readyq:
            pid = readyq.popleft()
            free_scn -= 1
            uptakes.append(now - inj_time[pid])
            heapq.heappush(ev, (now + P["clean"], seq, "ROOM_FREE", pid))
            seq += 1
            heapq.heappush(ev, (now + pats[pid]["dur"], seq, "SCAN_END", pid))
            seq += 1

    while ev:
        now, _, kind, pid = heapq.heappop(ev)
        room_area += busy_rooms * (now - last_t)
        last_t = now
        if kind == "ARR":
            if free_rooms > 0:
                take_room(pid, now)
            else:
                roomq.append(pid)
        elif kind == "READY":
            readyq.append(pid)
            start_scans(now)
        elif kind == "ROOM_FREE":
            free_rooms += 1
            heapq.heappush(free_ids, room_of[pid])
            busy_rooms -= 1
            if roomq:
                take_room(roomq.popleft(), now)
        else:
            free_scn += 1
            busy_scn_min += pats[pid]["dur"]
            ends.append(now)
            start_scans(now)
    return {
        "n_scanned": len(pats), "waits": waits,
        "n_waited": sum(1 for w in waits if w > 1e-9),
        "uptakes": uptakes, "peak_rooms": peak_rooms,
        "end": max(ends) if ends else 0.0,
        "room_min": room_area, "span": last_t - t0, "scn_busy": busy_scn_min,
        "planned_end": (max(p["plan_scan"] + p["dur"] for p in pats)
                        if pats else 0.0),
        "t0": t0, "room_use": room_use,
    }


def run_days(P: dict, rooms: int, n_days: int, seed: int, policy: str = "first"):
    """Many independent days; returns arrays of per-day summaries (common random numbers by day)."""
    out = {k: [] for k in ("scanned", "waited", "late_min", "peak", "util", "oow", "mean_up", "over")}
    use = np.zeros(rooms)
    for d in range(n_days):
        rng = np.random.default_rng([seed, d])
        R = draw_day(P, rng)
        r = simulate_day(P, R, rooms, policy)
        out["scanned"].append(r["n_scanned"])
        out["waited"].append(r["n_waited"])
        out["late_min"].append(r["end"] - r["planned_end"])
        out["peak"].append(r["peak_rooms"])
        lo, hi = P["window"]
        out["oow"].append(sum(1 for u in r["uptakes"] if u > hi + 1e-9) / max(1, len(r["uptakes"])))
        out["mean_up"].append(float(np.mean(r["uptakes"])) if r["uptakes"] else 0.0)
        out["util"].append(r["scn_busy"] / (P["n_scanners"] * P["day_min"]))
        out["over"].append(1.0 if r["end"] > P["day_min"] else 0.0)
        use += np.array(r["room_use"], float)
    res = {k: np.array(v) for k, v in out.items()}
    res["room_use_per_day"] = use / n_days
    return res


def mean_se(x):
    x = np.asarray(x, float)
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


# ------------------------------------------------------------------ area and staffing
def net_area(areas: dict, n_uptake: int, n_scanners: int, per_scanner: list, shared: list) -> float:
    tot = 0.0
    for k, v in areas.items():
        if k in ("wc_active_n", "uptake_each"):
            continue
        if k == "wc_active_each":
            tot += v * areas["wc_active_n"]
        elif k in per_scanner:
            tot += v * n_scanners
        else:
            tot += v
    tot += areas["uptake_each"] * n_uptake
    return tot


def gross_area(net: float, circulation: float) -> float:
    return net * circulation


def fte_required(seat_hours_per_day: float, shift_h: float, productive: float, op_days: float,
                 working_days: float, absence: float) -> tuple[float, float]:
    """Seats on shift needed, and the people (FTE) a roster needs to staff them all year."""
    seats = seat_hours_per_day / (shift_h * productive)
    people = seats * op_days / working_days * (1.0 + absence)
    return seats, people


# ------------------------------------------------------------------ availability
def avail_simple(f_per_a: float, mttr_d: float, pm_per_a: float, pm_d: float) -> float:
    """One minus the down fraction: failures x repair plus planned days, over a 365 d year."""
    return 1.0 - (f_per_a * mttr_d + pm_per_a * pm_d) / 365.0


def avail_renewal(f_per_a: float, mttr_d: float, pm_per_a: float, pm_d: float) -> float:
    """Alternating up and down periods: failures can only start while the scanner is UP."""
    up_days = 365.0 - pm_per_a * pm_d
    mtbf = up_days / f_per_a if f_per_a > 0 else float("inf")
    return (mtbf / (mtbf + mttr_d)) * (up_days / 365.0)


def k_of_n(a: float, n: int):
    """Probability of exactly k scanners up, k = 0..n, independent and equal."""
    return [math.comb(n, k) * a ** k * (1 - a) ** (n - k) for k in range(n + 1)]


def sim_year(f_per_a, mttr_d, pm_start_days, pm_d, rng, dt=0.25):
    """One year of one scanner on a grid of dt days: fixed planned windows, Poisson failures that can
    only start while the scanner is up, repairs of fixed length.  Returns a boolean array (True = up)."""
    n = int(round(365.0 / dt))
    up = np.ones(n, bool)
    for d0 in pm_start_days:
        up[int(round(d0 / dt)):int(round((d0 + pm_d) / dt))] = False
    lam = f_per_a / 365.0
    t = 0.0
    rep = max(1, int(round(mttr_d / dt)))
    while lam > 0:
        t += rng.exponential(1.0 / lam)
        i0 = int(t / dt)
        if i0 >= n:
            break
        if not up[i0]:
            continue
        up[i0:i0 + rep] = False
        t = (i0 + rep) * dt
    return up


def two_with_common(q_plan: float, q_fail: float, beta: float):
    """Two scanners: planned windows independent of everything; a share beta of the failure time is common to both.
    Returns (both up, exactly one up, none up)."""
    qi = q_plan + (1.0 - beta) * q_fail          # own, independent down time of one scanner
    qc = beta * q_fail                           # both down together
    up = (1.0 - qc)
    return up * (1.0 - qi) ** 2, up * 2.0 * qi * (1.0 - qi), qc + up * qi * qi


# ------------------------------------------------------------------ flows
def manhattan(a, b) -> float:
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def route_length(xy: dict, route: list[str]) -> float:
    return sum(manhattan(xy[route[i]], xy[route[i + 1]]) for i in range(len(route) - 1))


def _legs(xy, route):
    """Horizontal-then-vertical L-shaped legs of a route as axis-aligned segments."""
    segs = []
    for i in range(len(route) - 1):
        (x0, y0), (x1, y1) = xy[route[i]], xy[route[i + 1]]
        segs.append(((x0, y0), (x1, y0)))
        segs.append(((x1, y0), (x1, y1)))
    return [s for s in segs if s[0] != s[1]]


def _cross(s, t) -> bool:
    """Proper crossing of one horizontal and one vertical segment (touching ends do not count)."""
    for h, v in ((s, t), (t, s)):
        if h[0][1] == h[1][1] and v[0][0] == v[1][0]:
            x, y = v[0][0], h[0][1]
            xa, xb = sorted((h[0][0], h[1][0]))
            ya, yb = sorted((v[0][1], v[1][1]))
            if xa < x < xb and ya < y < yb:
                return True
    return False


def shared_way(xy: dict, route_a: list[str], route_b: list[str]) -> float:
    """Metres of corridor used by both routes (collinear legs laid on each other)."""
    tot = 0.0
    for s in _legs(xy, route_a):
        for t in _legs(xy, route_b):
            for i in (0, 1):                     # i = the coordinate that is constant along the leg
                if s[0][i] == s[1][i] == t[0][i] == t[1][i]:
                    j = 1 - i
                    a0, a1 = sorted((s[0][j], s[1][j])); b0, b1 = sorted((t[0][j], t[1][j]))
                    tot += max(0.0, min(a1, b1) - max(a0, b0))
    return tot


def crossings(xy: dict, route_a: list[str], route_b: list[str]) -> int:
    n = 0
    for s in _legs(xy, route_a):
        for t in _legs(xy, route_b):
            if _cross(s, t):
                n += 1
    return n


# ------------------------------------------------------------------ hot lab, services, access
def decay_factor(half_life_min: float, dt_min: float) -> float:
    return 0.5 ** (dt_min / half_life_min)


def vial_activity_needed(inj_times, syringe_MBq, assay_t, half_life_min, overfill) -> float:
    """Activity a vial must hold at its assay time to give each syringe `syringe_MBq` at its injection time."""
    return overfill * sum(syringe_MBq * 2.0 ** ((t - assay_t) / half_life_min) for t in inj_times)


def airflow_for_heat(P_kW: float, dT: float, rho: float, cp: float) -> float:
    """m3/s of supply air that carries away P_kW with a supply-to-room difference dT."""
    return P_kW * 1000.0 / (rho * cp * dT)


def ach(flow_m3s: float, volume_m3: float) -> float:
    return flow_m3s * 3600.0 / volume_m3


def leak_flow(Cd: float, area_m2: float, dp_Pa: float, rho: float) -> float:
    return Cd * area_m2 * math.sqrt(2.0 * dp_Pa / rho)


def ups_energy_kWh(P_kW: float, minutes: float, eta: float, dod: float) -> float:
    """Battery energy rating needed to carry P_kW for `minutes`, with inverter efficiency and depth of discharge."""
    return P_kW * minutes / 60.0 / (eta * dod)


def door_clear_m(width_m: float, side_each_m: float) -> float:
    return width_m + 2.0 * side_each_m


def passing_corridor_m(w1: float, w2: float, between: float, side_each: float) -> float:
    return w1 + w2 + between + 2.0 * side_each


def floor_pressure_kPa(mass_t: float, area_m2: float, g: float = 9.80665) -> float:
    return mass_t * 1000.0 * g / area_m2 / 1000.0


def hinge_load(mass_kg: float, door_w_m: float, hinge_spacing_m: float, g: float = 9.80665):
    """Vertical load per hinge and the horizontal pull on the upper hinge (centre of mass mid-door)."""
    return mass_kg * g / 2.0, mass_kg * g * (door_w_m / 2.0) / hinge_spacing_m
