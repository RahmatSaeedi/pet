"""Chapter 43 model: campus master planning and functional zoning.

Pure functions, no printing. Inputs are the teaching values of register group
ch43 (tag c, A-840 ... A-855) and published keys of Chapters 32 and 34, read by
name. Nothing here is a layout: slots are abstract positions of a 3x3 grid.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
from homayoun import data  # noqa: E402


def reg(name):
    return data.reg("ch43." + name)


def published(ch, key):
    """A value published by another chapter (expected/handover.json), by name."""
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)[key]["value"]


# ---------------------------------------------------------------- flows
FLOWS = ["people", "patients", "material", "product", "waste", "maintenance"]


def nodes():
    u = reg("units")
    return list(u["codes"]) + list(u["gates"])


def product_weight():
    """dose_value x (1 - exp(-lambda t)), t = pitch / cart speed (A-842)."""
    w = reg("flow_weights")
    u = reg("units")
    t_min = u["pitch_m"] / w["cart_speed_m_per_s"] / 60.0 + w["handling_min_per_module"]
    lam = math.log(2.0) / data.half_life("F-18", "min")
    return w["product_dose_value"] * (1.0 - math.exp(-lam * t_min)), t_min, lam


def weights():
    w = reg("flow_weights")
    out = dict(w["base_weight"])
    out["product"] = product_weight()[0]
    return out


def flow_pairs():
    """[(flow, i, j, trips)] with node indices (units 0..8, gates 9, 10)."""
    idx = {c: k for k, c in enumerate(nodes())}
    out = []
    for f, rows in reg("flow_trips").items():
        for a, b, n in rows:
            out.append((f, idx[a], idx[b], float(n)))
    return out


def conflict_K():
    c = reg("conflict_matrix")
    return np.array(c["K"], dtype=float), c["order"]


# ---------------------------------------------------------------- geometry
SLOTS = [(r, c) for r in range(3) for c in range(3)]
GATE_XY = [(-1, 1), (3, 1)]


def positions(perm):
    """perm[u] = slot of unit u -> coordinates of the 9 units and 2 gates."""
    return [SLOTS[s] for s in perm] + GATE_XY


def travel_cost(perm, weighted=True, w=None):
    xy = positions(perm)
    w = weights() if w is None else w
    tot = 0.0
    for f, i, j, n in flow_pairs():
        d = abs(xy[i][0] - xy[j][0]) + abs(xy[i][1] - xy[j][1])
        tot += (w[f] if weighted else 1.0) * n * d
    return tot


def cost_by_flow(perm):
    xy = positions(perm)
    w = weights()
    out = {f: 0.0 for f in FLOWS}
    for f, i, j, n in flow_pairs():
        d = abs(xy[i][0] - xy[j][0]) + abs(xy[i][1] - xy[j][1])
        out[f] += w[f] * n * d
    return out


def all_costs(w=None):
    """Cost of every one of the 9! assignments (vectorised)."""
    perms = np.array(list(itertools.permutations(range(9))), dtype=np.int8)
    rows = perms // 3
    cols = perms % 3
    w = weights() if w is None else w
    tot = np.zeros(len(perms))
    for f, i, j, n in flow_pairs():
        if i < 9:
            ri, ci = rows[:, i], cols[:, i]
        else:
            ri, ci = GATE_XY[i - 9]
        if j < 9:
            rj, cj = rows[:, j], cols[:, j]
        else:
            rj, cj = GATE_XY[j - 9]
        tot += w[f] * n * (np.abs(ri - rj) + np.abs(ci - cj))
    return perms, tot


def perm_from_grid(layout):
    """layout: 3 rows of 3 unit codes -> perm (unit index -> slot)."""
    codes = reg("units")["codes"]
    perm = [None] * 9
    for s, code in enumerate(sum(layout, [])):
        perm[codes.index(code)] = s
    return tuple(perm)


def grid_from_perm(perm):
    codes = reg("units")["codes"]
    g = [["?"] * 3 for _ in range(3)]
    for u, s in enumerate(perm):
        g[s // 3][s % 3] = codes[u]
    return g


def two_opt(perm):
    """Greedy pairwise-swap descent: take the best improving swap until none."""
    perm = list(perm)
    cur = travel_cost(perm)
    steps = 0
    while True:
        best = (cur, None)
        for a, b in itertools.combinations(range(9), 2):
            q = perm[:]
            q[a], q[b] = q[b], q[a]
            c = travel_cost(q)
            if c < best[0] - 1e-9:
                best = (c, q)
        if best[1] is None:
            return tuple(perm), cur, steps
        perm, cur = best[1], best[0]
        steps += 1


# ---------------------------------------------------------------- routing
def valid_nodes():
    return set(SLOTS) | set(GATE_XY)


def mono_paths(a, b):
    """All shortest grid paths a -> b through valid nodes (list of node lists)."""
    ok = valid_nodes()
    out = []

    def go(p):
        cur = p[-1]
        if cur == b:
            out.append(p[:])
            return
        for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nxt = (cur[0] + d[0], cur[1] + d[1])
            if nxt in ok and abs(nxt[0] - b[0]) + abs(nxt[1] - b[1]) < abs(cur[0] - b[0]) + abs(cur[1] - b[1]):
                p.append(nxt)
                go(p)
                p.pop()
    go([a])
    return out


def edges_of(path):
    return [tuple(sorted((path[k], path[k + 1]))) for k in range(len(path) - 1)]


def route_all(perm, order=None):
    """Greedy routing in flow order. A route minimises the conflict weight it
    adds on edges already used by other flows; ties break by first path found.
    Returns (use, trips): use[flow] = set of edges, trips[flow][edge] = trips."""
    K, korder = conflict_K()
    kidx = {f: k for k, f in enumerate(korder)}
    xy = positions(perm)
    pairs = flow_pairs()
    order = order or FLOWS
    use = {f: {} for f in FLOWS}
    for f in order:
        for ff, i, j, n in pairs:
            if ff != f:
                continue
            best = None
            for p in mono_paths(xy[i], xy[j]):
                pen = 0.0
                for e in edges_of(p):
                    for g in FLOWS:
                        if g != f and e in use[g]:
                            pen += K[kidx[f], kidx[g]]
                if best is None or pen < best[0] - 1e-12:
                    best = (pen, p)
            for e in edges_of(best[1]):
                use[f][e] = use[f].get(e, 0.0) + n
    return use


def crossing_counts(use):
    """N_x: sum over edges and conflicting flow pairs of K (edge used by both);
    E_x: the same with the product of the two trip counts on the edge."""
    K, korder = conflict_K()
    kidx = {f: k for k, f in enumerate(korder)}
    nx = 0.0
    ex = 0.0
    edges = set()
    for f in FLOWS:
        edges |= set(use[f])
    for e in edges:
        for f, g in itertools.combinations(FLOWS, 2):
            if e in use[f] and e in use[g]:
                k = K[kidx[f], kidx[g]]
                nx += k
                ex += k * use[f][e] * use[g][e]
    return nx, ex


def best_routing(perm):
    """Best N_x over all 720 priority orders (a different procedure from the
    single greedy order: it searches the ORDER of routing)."""
    res = []
    for order in itertools.permutations(FLOWS):
        use = route_all(perm, list(order))
        res.append((crossing_counts(use), order))
    res.sort(key=lambda t: (t[0][0], t[0][1]))
    return res[0], res[-1], len(res)


# ---------------------------------------------------------------- interleaving
def chords_interleave(a, b, c, d):
    """Do chords (a,b) and (c,d) of a circle cross? Points are positions on the
    circle; they cross exactly when one of c,d lies strictly between a and b."""
    lo, hi = sorted((a, b))
    inside = lambda x: lo < x < hi
    return inside(c) != inside(d)


# ---------------------------------------------------------------- zone graph
def zone_graph():
    z = reg("zone_graph")
    return z


def zone_paths(flow, extra_edges=(), ignore_ban=False):
    """All shortest paths of a zone flow avoiding its forbidden nodes."""
    z = zone_graph()
    adj = {n: set() for n in z["nodes"]}
    for a, b in list(z["edges"]) + list(extra_edges):
        adj[a].add(b)
        adj[b].add(a)
    src, dst = z["flows"][flow]
    ban = set() if ignore_ban else set(z["forbidden_nodes"][flow])
    best = []
    bl = 10 ** 9

    def go(p):
        nonlocal best, bl
        if len(p) - 1 > bl:
            return
        if p[-1] == dst:
            if len(p) - 1 < bl:
                bl, best = len(p) - 1, []
            best.append(p[:])
            return
        for nx in adj[p[-1]]:
            if nx not in p and nx not in ban:
                p.append(nx)
                go(p)
                p.pop()
    go([src])
    return best


def zone_crossings(extra_edges=()):
    """Minimum boundary crossings per flow, trips/day, and shared boundary edges
    between conflicting flows (each flow takes its first shortest path)."""
    z = zone_graph()
    out = {}
    for f in z["flows"]:
        ps = zone_paths(f, extra_edges)
        out[f] = (len(ps[0]) - 1, ps, z["trips_per_day"][f])
    return out


# ---------------------------------------------------------------- pressure
def cascade_ranges(step, sink=False, max_drop=None):
    """Feasible range of p_a - p_b for every door, from difference constraints
    p_a - p_b >= lo (written as p_b - p_a <= -lo) and door limits |p_a - p_b| <=
    max_drop; Floyd-Warshall on the constraint graph. Rooms: see A-847.
    Returns (feasible, ranges{door: (lo, hi)}, order)."""
    pc = reg("pressure_cascade")
    max_drop = pc["max_drop_Pa"] if max_drop is None else max_drop
    rooms = list(pc["rooms"]) + (["SINK"] if sink else [])
    ix = {r: k for k, r in enumerate(rooms)}
    n = len(rooms)
    INF = float("inf")
    d = np.full((n, n), INF)
    np.fill_diagonal(d, 0.0)

    def ge(a, b, v):
        """p_a - p_b >= v  ->  p_b - p_a <= -v : edge a -> b weight -v."""
        d[ix[a], ix[b]] = min(d[ix[a], ix[b]], -v)

    def le(a, b, v):
        """p_a - p_b <= v  : edge b -> a weight v."""
        d[ix[b], ix[a]] = min(d[ix[b], ix[a]], v)

    s = step
    ge("LOBBY", "EXT", s)
    ge("GOWN", "LOBBY", s)
    ge("PREP", "GOWN", s)
    ge("DISP", "PREP", s)
    ge("QC", "LOBBY", s)
    le("QC", "GOWN", 0.0)
    ge("DISP", "CELL", s)
    le("DISP", "CELL", pc["max_isolator_inward_Pa"])
    le("RADC", "LOBBY", -s)
    doors = [("EXT", "LOBBY"), ("LOBBY", "GOWN"), ("GOWN", "PREP"), ("PREP", "DISP"),
             ("DISP", "CELL"), ("LOBBY", "QC"), ("LOBBY", "RADC")]
    if sink:
        doors += [("DISP", "SINK"), ("SINK", "RADC")]
        ge("DISP", "SINK", s)
        ge("SINK", "RADC", s)
    else:
        doors += [("DISP", "RADC")]
        ge("DISP", "RADC", s)
    for a, b in doors:
        le(a, b, max_drop)
        le(b, a, max_drop)
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i, k] + d[k, j] < d[i, j]:
                    d[i, j] = d[i, k] + d[k, j]
    feasible = all(d[i, i] >= -1e-9 for i in range(n))
    ranges = {}
    for a, b in doors:
        # p_a - p_b <= d(b -> a) ; p_a - p_b >= -d(a -> b)
        ranges[(a, b)] = (-d[ix[a], ix[b]], d[ix[b], ix[a]])
    return feasible, ranges, doors


def door_flow(dp, area=None, cd=None, rho=None):
    pc = reg("pressure_cascade")
    area = pc["door_area_m2"] if area is None else area
    cd = pc["discharge_coefficient"] if cd is None else cd
    rho = pc["air_density_kg_per_m3"] if rho is None else rho
    v = math.sqrt(2.0 * dp / rho)
    return v, cd * area * v


# ---------------------------------------------------------------- dose boundary
def buildup_concrete(mfp):
    """Chapter 33 concrete 0.5 MeV buildup at 1,2,4,7,10 mfp, log-log
    interpolated; below 1 mfp linear to B = 1 at 0."""
    xs = [1, 2, 4, 7, 10]
    ys = [published(33, f"buildup.concrete.0p5MeV.at_{x}mfp") for x in xs]
    if mfp <= 0:
        return 1.0
    if mfp < 1:
        return 1.0 + (ys[0] - 1.0) * mfp
    for k in range(len(xs) - 1):
        if xs[k] <= mfp <= xs[k + 1]:
            t = (math.log(mfp) - math.log(xs[k])) / (math.log(xs[k + 1]) - math.log(xs[k]))
            return math.exp(math.log(ys[k]) + t * (math.log(ys[k + 1]) - math.log(ys[k])))
    raise ValueError("beyond 10 mfp")


def transmission(t_cm):
    """exp(-mu t) B(mu t) with mu and B from the SAME producer (D-943):
    Chapter 33's no-coherent 511 keV coefficient, which its buildup table
    (given at 0.5 MeV) was fitted against. The narrow-beam comparator elsewhere
    uses Chapter 34's TOTAL coefficient, a different quantity on purpose."""
    mu = published(33, "attenuation.concrete.0p511MeV.mu_per_cm_no_coherent")
    mfp = mu * t_cm
    return math.exp(-mfp) * buildup_concrete(mfp), mfp


def dose_at(r_m, t_cm, d1=None, T=1.0):
    d1 = published(34, "uptake_room.D1_annual_at_1m") if d1 is None else d1
    b, _ = transmission(t_cm)
    return d1 * b * T / r_m ** 2


def boundary_radius(limit, t_cm, d1=None, T=1.0):
    """Distance (m) from the source at which the annual dose falls to `limit`."""
    d1 = published(34, "uptake_room.D1_annual_at_1m") if d1 is None else d1
    b, _ = transmission(t_cm)
    return math.sqrt(d1 * b * T / limit)


# ---------------------------------------------------------------- traffic
def overlaps_per_hour(l1, t1_s, l2, t2_s):
    """Expected overlaps per hour of two independent Poisson streams that each
    occupy a gate: l1 l2 (tau1 + tau2), with tau in hours."""
    return l1 * l2 * (t1_s + t2_s) / 3600.0


def deliveries():
    h = data.register()["hospitals"]
    d = reg("delivery")
    thalf = data.half_life("F-18", "min")
    out = []
    for key in ("h_a", "h_b", "h_c"):
        km, tmin, npat = h[key]["value"]
        first = h["first_injection_after_arrival_min"]["value"]
        gap = h["injection_interval_min"]["value"]
        facs = [2.0 ** ((tmin + first + gap * k) / thalf) for k in range(int(npat))]
        a_ship = sum(d["dose_activity_MBq_at_injection"] * f for f in facs)
        out.append(dict(key=key, km=km, t_min=tmin, n=int(npat), f_arrive=2.0 ** (tmin / thalf),
                        f_last=max(facs), a_ship=a_ship, vans=math.ceil(npat / d["van_capacity_doses"]),
                        ok=2.0 ** (tmin / thalf) <= d["max_decay_factor"]))
    return out, thalf


def max_range_min():
    d = reg("delivery")
    return data.half_life("F-18", "min") * math.log(d["max_decay_factor"]) / math.log(2.0)


# ---------------------------------------------------------------- space
def space():
    s = reg("space_programme")
    codes = reg("units")["codes"]
    rows = []
    for c in codes:
        net = s["net_m2"][c]
        eta = s["net_to_gross"][c]
        gross = net / eta
        fl = s["floors"][c]
        rows.append((c, net, eta, gross, fl, gross / fl))
    return rows, s["site_to_footprint"]


# ---------------------------------------------------------------- demand
def demand(scn, t):
    d = reg("demand_scenarios")
    pop0 = data.reg("campus.catchment_population")
    g = data.reg("campus.population_growth")
    pop = pop0 * (1.0 + g) ** t
    rate = d["base_exam_rate_per_1000"] * (1.0 + d["exam_rate_growth_per_a"][scn]) ** t
    return pop * rate / 1000.0 * d["campus_share"]


def scanners_needed(scn, t):
    return math.ceil(demand(scn, t) / reg("demand_scenarios")["scanner_capacity_per_a"])


def option_npv(option, scn, margin_per_exam=None, horizon=None, lag=1):
    """Incremental cost (currency, present value) of three expansion options
    beyond two installed scanners. See lesson sec-ch43-h4-three. `lag` is the
    number of years by which the late option buys after the need."""
    d = reg("demand_scenarios")
    c = reg("expansion_costs")
    horizon = d["horizon_years"] if horizon is None else horizon
    margin_per_exam = c["margin_per_exam"] if margin_per_exam is None else margin_per_exam
    r = c["discount_rate"]
    cap = d["scanner_capacity_per_a"]
    a_s = c["expansion_area_per_scanner_m2"]
    area_cost = a_s * c["cost_per_m2_gross"]
    fit = c["scanner_fitout_per_unit"]
    k_prov = 4
    pv = 0.0
    installed = 2
    parts = {"build": 0.0, "fitout": 0.0, "disruption": 0.0, "unmet": 0.0}
    if option == "provision":
        parts["build"] += c["shell_premium_fraction"] * area_cost * (k_prov - 2)
    for t in range(horizon + 1):
        need = scanners_needed(scn, t)
        if option == "retrofit":
            target = scanners_needed(scn, max(t - lag, 0))
            while installed < target:
                installed += 1
                parts["build"] += area_cost * c["retrofit_multiplier"] / (1 + r) ** t
                parts["fitout"] += fit / (1 + r) ** t
                parts["disruption"] += c["disruption_per_year_of_works"] / (1 + r) ** t
        elif option == "provision":
            while installed < need:
                installed += 1
                if installed <= k_prov:
                    parts["build"] += area_cost / (1 + r) ** t
                else:
                    parts["build"] += area_cost * c["retrofit_multiplier"] / (1 + r) ** t
                    parts["disruption"] += c["disruption_per_year_of_works"] / (1 + r) ** t
                parts["fitout"] += fit / (1 + r) ** t
        elif option == "modular":
            while installed < need:
                installed += 1
                parts["build"] += area_cost * (1 + c["modular_extra_fraction"]) / (1 + r) ** t
                parts["fitout"] += fit / (1 + r) ** t
        unmet = max(0.0, demand(scn, t) - cap * installed)
        parts["unmet"] += margin_per_exam * unmet / (1 + r) ** t
    return sum(parts.values()), parts


def breakeven_probability(t_need=8.0):
    """Provision pays the premium P now; it saves, if the scanner is needed in
    year t_need, the retrofit extra (multiplier - 1) A and the disruption D,
    both discounted. p* = P / (saving)."""
    c = reg("expansion_costs")
    area_cost = c["expansion_area_per_scanner_m2"] * c["cost_per_m2_gross"]
    prem = c["shell_premium_fraction"] * area_cost
    delta = (1.0 + c["discount_rate"]) ** (-t_need)
    saving = delta * (area_cost * (c["retrofit_multiplier"] - 1.0) + c["disruption_per_year_of_works"])
    return prem, saving, prem / saving


def zone_bridges(flow):
    """Edges that EVERY route of the flow must use (removing one disconnects
    source from destination), computed on the full allowed graph."""
    z = zone_graph()
    src, dst = z["flows"][flow]
    ban = set(z["forbidden_nodes"][flow])
    edges = [tuple(e) for e in z["edges"] if e[0] not in ban and e[1] not in ban]

    def connected(es):
        adj = {}
        for a, b in es:
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)
        seen, q = {src}, [src]
        for u in q:
            for v in adj.get(u, ()):
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        return dst in seen
    return [e for e in edges if not connected([x for x in edges if x != e])]


def gate_streams():
    """Daily arrivals at the gates built from the flow table (A-841), the
    delivery plan (A-849) and the traffic assumptions (A-848). Every row of
    the flow table that touches G2 counts as a vehicle arrival: material
    trucks, the waste pickup AND the maintenance trips; plus the delivery vans."""
    t = reg("traffic")
    trips = reg("flow_trips")
    pers = sum(n for a, b, n in trips["people"] if "G1" in (a, b))
    pers += sum(n for a, b, n in trips["patients"] if "G1" in (a, b))
    cars = pers * t["car_share"] / t["persons_per_car"]
    trucks = sum(n for a, b, n in trips["material"] if "G2" in (a, b))
    pick = sum(n for a, b, n in trips["waste"] if "G2" in (a, b))
    maint = sum(n for a, b, n in trips["maintenance"] if "G2" in (a, b))
    vans = sum(h["vans"] for h in deliveries()[0])
    ind = trucks + pick + maint + vans
    return dict(persons=pers, cars=cars, trucks=trucks, pickups=pick, maintenance=maint, vans=vans,
                industrial=ind, lam_clin=cars * t["clinical_peak_hour_share"],
                lam_ind=ind / t["industrial_window_h"])
