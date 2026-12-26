r"""DS-VII: which of today's choices still stand when one number changes.

Five choices of a site and campus concept (cell, hand-over numbers, land, layout, heavy
route and growth) and, for each, the value of one input at which the choice changes.
Inputs come by key from the hand-over files, by name from the registers, or from the
owner's own functions; no printed row is read. Nothing here is a design value.
"""
from __future__ import annotations

import copy
import itertools
import json
import math
import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
for p_ in (COMP, HERE):
    if p_ not in sys.path:
        sys.path.insert(0, p_)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun import report as _report  # noqa: E402
from homayoun.report import ROOT  # noqa: E402,F401

R = data.reg
NL = chr(10)
STEPS = R("ds7.change_steps")["fractions"]           # 0.10, 0.25, 0.50
_CACHE: dict = {}


class Report(_report.Report):
    """The book's report, with long text wrapped instead of refused."""

    def line(self, text=""):
        t = str(text)
        for x in textwrap.wrap(t, _report.WIDTH, subsequent_indent="      ", drop_whitespace=True) if len(t) > _report.WIDTH else [t]:
            super().line(x)


def val(chapter: int, key: str) -> float:
    path = os.path.join(COMP, f"ch{chapter:02d}", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


def factors():
    return [1 + s * f for f in STEPS for s in (-1, 1)]


# ---- choice 1: the cell (Chapter 42, supplementary lesson) -------------------
def cells():
    m = load(42, "l_mcda")
    if "cells" not in _CACHE:
        F, X, Y = m.layers()
        K = m.K
        w = np.array([K["w_seis"], K["w_flood"], K["w_pop"], K["w_water"], K["w_access"]])
        _CACHE["cells"] = (m, F, w, K)
    return _CACHE["cells"]


def rank(F=None, w=None, pga=None, margin=None):
    """Cells in order of score after the two exclusion conditions; scores; utilities; kept."""
    m, F0, w0, K = cells()
    F = F0 if F is None else F
    w = w0 if w is None else np.asarray(w) / np.sum(w)
    ok = (F[:, 0] <= (K["excl_pga_g"] if pga is None else pga)) & (F[:, 1] >= (K["excl_flood_m"] if margin is None else margin))
    A = F[ok]
    lo, hi = A.min(0), A.max(0)
    U = np.full(F.shape, np.nan)
    Z = (A - lo) / (hi - lo)
    U[ok] = np.where(m.BENEFIT, Z, 1 - Z)
    s = np.where(ok, np.nan_to_num(U) @ w, -9.0)
    return np.argsort(-s), s, U, int(ok.sum())


def top():
    """Indices of cell one, two, three with the base weights."""
    return [int(i) for i in rank()[0][:3]]


def weight_turn(i: int, F=None) -> tuple:
    """Weight of criterion i (others in the same proportion) range in which cell one is first,
    among all kept cells; exact between straight lines, None where there is no limit."""
    a = top()[0]
    _, w0 = cells()[1], cells()[2]
    U = rank(F)[2]
    rest = w0 / (1 - w0[i])
    lo, hi = 0.0, 1.0
    for k in np.where(~np.isnan(U[:, 0]))[0]:
        if k == a:
            continue
        d = U[a] - U[k]
        c0 = float(d @ rest - d[i] * rest[i])          # lead when the weight is 0
        c1 = float(d[i])                               # lead when the weight is 1
        if (c0 >= 0) != (c1 >= 0):
            x = c0 / (c0 - c1)
            if c1 > 0:
                lo = max(lo, x)
            else:
                hi = min(hi, x)
        elif c0 < 0:
            return None
    return lo, hi


def stepped(i: int, f: float):
    """The weights of task 1: weight i becomes f times itself, the others keep their proportions
    and fill the sum up to one."""
    w0 = cells()[2]
    x = w0 * (1 - w0[i] * f) / (1 - w0[i])
    x[i] = w0[i] * f
    return x


def weight_steps() -> list:
    """The steps of the test that put another cell first: (criterion, factor, cell)."""
    a = top()[0]
    r = [(i, f, int(rank(w=stepped(i, f))[0][0])) for i in range(5) for f in factors()]
    return [t for t in r if t[2] != a]


def limit_turn(which: str) -> tuple:
    """Our two exclusion limits, lowered: value at which another cell is first, relative change, cell."""
    K, a = cells()[3], top()[0]
    today = K["excl_pga_g"] if which == "pga" else K["excl_flood_m"]
    f = 1.0
    while int(rank(**{which: today * f})[0][0]) == a:
        f -= 0.0005
    return today * f, f - 1, int(rank(**{which: today * f})[0][0])


def corners(x: float = 0.10) -> int:
    """All five weights up or down by x together (then divided by their sum): 32 cases, those with cell two first."""
    b = top()[1]
    return sum(int(rank(w=cells()[2] * np.array(s))[0][0]) == b for s in itertools.product((1 - x, 1 + x), repeat=5))


def flood_to(j: int) -> float:
    """Relative cut of the flood weight that puts another cell first when all of it goes to weight j."""
    w0, a = cells()[2], top()[0]
    for k in range(1, 1000):
        x = w0.copy()
        x[1] -= w0[1] * k / 1000
        x[j] += w0[1] * k / 1000
        if int(rank(w=x)[0][0]) != a:
            return k / 1000
    return math.nan


def pga_with_flood(f: float) -> float:
    """Acceleration of cell one (relative rise) that is enough when the flood weight is already f times itself."""
    a = top()[0]
    for k in range(0, 1000):
        G = cells()[1].copy()
        G[a, 0] *= 1 + k / 1000
        if int(rank(G, w=stepped(1, f))[0][0]) != a:
            return k / 1000
    return math.nan


def datum_turn(i: int, cell: int, sign: int, limit: float = 1.0, F=None):
    """Smallest relative change (steps of 0.0001) of one datum of one cell that dethrones cell one."""
    a = top()[0]
    lo, hi = 0.0, None
    for k in range(1, int(limit * 1000) + 1):
        if _first_with(i, cell, 1 + sign * k / 1000) != a:
            hi = k / 1000
            break
        lo = k / 1000
    if hi is None:
        return None
    for _ in range(30):
        mid = (lo + hi) / 2
        if _first_with(i, cell, 1 + sign * mid) != a:
            hi = mid
        else:
            lo = mid
    G = cells()[1][cell, i] * (1 + sign * hi)
    return sign * hi, float(G), int(_first_with(i, cell, 1 + sign * hi))


def _first_with(i, cell, f):
    G = cells()[1].copy()
    G[cell, i] *= f
    return int(rank(G)[0][0])


def common_pga(f: float, limit_too: bool = False) -> tuple:
    """The same factor on the acceleration of every cell (and on the limit): first cell, number kept."""
    G = cells()[1].copy()
    G[:, 0] *= f
    o, _, _, n = rank(G, pga=cells()[3]["excl_pga_g"] * f if limit_too else None)
    return int(o[0]), n


def river_up(d: float) -> dict:
    """The same rise d (m) of the flood level at every cell."""
    G = cells()[1].copy()
    G[:, 1] -= d
    o, s, U, n = rank(G)
    a, b, _ = top()
    return dict(first=int(o[0]), second=int(o[1]), lead=float(s[o[0]] - s[o[1]]), n=n, margin_two=float(G[b, 1]),
                margin_one=float(G[a, 1]), two_in=bool(s[b] > -1), flood_weight=weight_turn(1, G)[0])


def draws(concentration: float, n: int = 20000) -> tuple:
    """Share of random weight sets in which cell one, two is first; mean relative s.d. of a weight."""
    _, _, w0, K = cells()
    U = rank()[2]
    ix = np.where(~np.isnan(U[:, 0]))[0]
    W = np.random.default_rng(K["seed"] + 1).dirichlet(concentration * w0, n)
    q = ix[np.argmax(W @ U[ix].T, 1)]
    a, b, _ = top()
    return float((q == a).mean()), float((q == b).mean()), W.std(0) / w0


# ---- choice 2: the numbers the site hands over --------------------------------
def handed() -> dict:
    a1, a2, a3 = (val(42, f"seismic.pga_{t}_a") for t in (475, 2475, 10000))
    z1, z2 = val(42, "flood.level_100a_ML"), val(42, "flood.level_1e4a_ML")
    gum = lambda T: -math.log(-math.log(1 - 1 / T))  # noqa: E731
    scale = (z2 - z1) / (gum(1e4) - gum(100))
    v, g = val(42, "wind.V10min_50a"), val(42, "wind.gust_factor_3s")
    slope = math.log(10000 / 2475) / math.log(a3 / a2)
    m42 = load(42, "common")
    return dict(a475=a1, a2475=a2, a1e4=a3, z100=z1, z1e4=z2, slope=slope, scale=scale, v=v, gust=v * g,
                truth=float(m42.flood_truth(1e4)))


def frequency_factor(x: float) -> tuple:
    """How many times rarer is a level x (fraction) above the 10,000-year one: ground, river."""
    h = handed()
    return (1 + x) ** h["slope"], math.exp(x * h["z1e4"] / h["scale"])


def capacity_ratio(target: float = 1e-5, beta: float = 0.4) -> tuple:
    """Median capacity over the 1e-4 level for the failure frequency `target`: curve of
    Chapter 42, and the invented power law of Chapter 41. Same integral, only the curve differs."""
    m42, c42, m41 = load(42, "model"), load(42, "common"), load(41, "model")
    zs, lams = c42.Z_GRID, c42.curve("pga")
    a = float(m42.level_at_rate(zs, lams, 1e-4))
    lo, hi = a, 8 * a
    for _ in range(60):
        mid = (lo + hi) / 2
        if m42.pf_numeric(zs, lams, mid, beta) > target:
            lo = mid
        else:
            hi = mid
    d = R("ch41.seismic")
    h0, a0, p = d["H0_per_a"], d["a0_g"], d["slope_p"]
    return lo / a, m41.capacity_for(target, beta, h0, a0, p) / m41.level_for(1e-4, h0, a0, p)


# ---- choice 3: land ------------------------------------------------------------
def land() -> dict:
    m = load(43, "model")
    rows, ratio = m.space()
    foot = {r[0]: r[5] for r in rows}
    F = sum(foot.values())
    pitch = R("ch43.units")["pitch_m"]
    grid = 9 * pitch ** 2
    add = R("ch43.expansion_costs")["expansion_area_per_scanner_m2"]
    two = sum(r[3] / 2 for r in rows)
    return dict(foot=foot, F=F, ratio=ratio, site=F * ratio, grid=grid, block=pitch ** 2, turn=grid / F, add=add,
                two=two * ratio, no_reactor=(F - foot["R"]) * ratio, eta=val(43, "space.site_area") * 1e4)


# ---- choice 4: the layout --------------------------------------------------------
def layouts():
    """The 864 zoned layouts and all layouts of Chapter 43: cost, crossing score, positions."""
    if "lay" not in _CACHE:
        m, fc, ls = load(43, "model"), load(43, "fullcount"), load(43, "l_e3_search")
        perms, J = m.all_costs()
        N = fc.scores(perms)
        z = np.where(ls.zoned_mask(perms))[0]
        _CACHE["lay"] = dict(m=m, fc=fc, perms=perms, J=J, N=N, z=z, B=m.perm_from_grid(ls.LAY_B))
    return _CACHE["lay"]


def name(p) -> str:
    return "/".join("".join(x) for x in layouts()["m"].grid_from_perm(tuple(int(v) for v in p)))


def front(J, N) -> list:
    out, best = [], math.inf
    for i in np.lexsort((N, J)):
        if N[i] < best:
            best = N[i]
            out.append(int(i))
    return out


def price_steps(J, N) -> list:
    """[(q from which this layout has the lowest J + q N, index)] for q from 0 upward."""
    f = front(J, N)
    cur, out = f[0], [(0.0, f[0])]
    while True:
        c = [((J[i] - J[cur]) / (N[cur] - N[i]), N[i], i) for i in f if N[i] < N[cur]]
        if not c:
            return out
        q, _, cur = min(c)
        out.append((float(q), cur))


def zoned():
    d = layouts()
    return d["perms"][d["z"]], d["J"][d["z"]], d["N"][d["z"]]


def zoning_price(q: float) -> float:
    d = layouts()
    s = d["J"] + q * d["N"]
    return float(s[d["z"]].min() / s.min() - 1)


def order_scores():
    """Crossing score of the 864 zoned layouts for each of the 720 orders in which the six
    flows choose their streets; row 0 is the order Chapter 43 uses."""
    if "ord" not in _CACHE:
        d = layouts()
        m, P = d["m"], d["perms"][d["z"]]
        keep = list(m.FLOWS)
        try:
            rows = []
            for o in itertools.permutations(keep):
                m.FLOWS = list(o)
                rows.append(d["fc"].scores(P))
        finally:
            m.FLOWS = keep
        _CACHE["ord"] = np.array(rows)
    return _CACHE["ord"]


def relations(P) -> dict:
    """Three relations of a layout: imaging beside administration, processing in the middle
    row, reactor beside processing."""
    ix = {c: k for k, c in enumerate(R("ch43.units")["codes"])}
    r, c = P // 3, P % 3
    near = lambda a, b: (abs(r[:, ix[a]].astype(int) - r[:, ix[b]]) + abs(c[:, ix[a]].astype(int) - c[:, ix[b]])) == 1  # noqa: E731
    return dict(TA=near("T", "A"), Pmid=r[:, ix["P"]] == 1, RP=near("R", "P"))


def by_order(q: float) -> dict:
    """With price q: how many different first layouts the 720 orders give, how often the
    layout of order 0 stays first, and the share of orders whose first layout has a relation."""
    P, J, _ = zoned()
    w = np.argmin(J + q * order_scores(), 1)
    rel = relations(P)
    return dict(first=int(w[0]), kinds=len(set(w)), same=int((w == w[0]).sum()), n=len(w), winners=set(int(k) for k in w),
                share={k: float(v[w].mean()) for k, v in rel.items()}, chance={k: float(v.mean()) for k, v in rel.items()})


def kept_loss(q: float):
    """Loss of keeping the winner of order 0 in each of the 720 orders, over the best of that order."""
    P, J, N = zoned()
    t = J + q * order_scores()
    return t[:, int(np.argmin(J + q * N))] / t.min(1) - 1


def designer_beaten() -> int:
    """In how many of the 720 orders a zoned layout has both a lower J and a lower N_x than the designer's."""
    P, J, _ = zoned()
    k = int(np.where((P == np.array(layouts()["B"])).all(1))[0][0])
    return sum(bool(((J < J[k]) & (s < s[k])).any()) for s in order_scores())


def without(q: float, drop) -> dict:
    """Share of the 720 orders whose winner has each relation when the trips for which
    drop(i, j) is true are taken out (indices of units; 9 and 10 are the two gates)."""
    d = layouts()
    m = d["m"]
    P = zoned()[0]
    keep, flows = m.flow_pairs, list(m.FLOWS)
    pairs = [t for t in keep() if not drop(t[1], t[2])]
    m.flow_pairs = lambda: pairs
    try:
        J, rows = _costs(P, m.weights()), []
        for o in itertools.permutations(flows):
            m.FLOWS = list(o)
            rows.append(d["fc"].scores(P))
    finally:
        m.flow_pairs, m.FLOWS = keep, flows
    w = np.argmin(J + q * np.array(rows), 1)
    return {k: float(v[w].mean()) for k, v in relations(P).items()}


def causes(q: float) -> dict:
    """Which trips make the two relations: share of orders with each relation, without the trips named."""
    ix = {c: k for k, c in enumerate(layouts()["m"].nodes())}
    T, A, P, L, W, G = (ix[c] for c in ("T", "A", "P", "L", "W", "G1"))
    return dict(no_AT=without(q, lambda i, j: {i, j} == {A, T}), no_gate=without(q, lambda i, j: G in (i, j)),
                no_PLW=without(q, lambda i, j: P in (i, j) and bool({i, j} & {L, W})))


def best_streets() -> dict:
    """Stored result of ds7_streets.py (exact lowest N_x over all equally short streets)."""
    if "str" not in _CACHE:
        with open(os.path.join(HERE, "expected", "ds7_streets.json"), encoding="utf-8") as fh:
            _CACHE["str"] = json.load(fh)
        _CACHE["str"]["zoned"] = np.array(_CACHE["str"]["zoned"])
    return _CACHE["str"]


def best_winner(q: float) -> int:
    return int(np.argmin(zoned()[1] + q * best_streets()["zoned"]))


def relation_price(q: float, k: str) -> float:
    """Best streets: lowest total with the relation over the lowest total without it, minus one."""
    P, J, _ = zoned()
    t, v = J + q * best_streets()["zoned"], relations(P)[k]
    return float(t[v].min() / t[~v].min() - 1)


def by_weight(q: float) -> list:
    """One flow weight changed at a time (order 0): layouts that become first, with their loss."""
    d = layouts()
    P, J, N = zoned()
    k0 = int(np.argmin(J + q * N))
    out = []
    for f in d["m"].FLOWS:
        for x in factors():
            w = dict(d["m"].weights())
            w[f] *= x
            t = np.array(_costs(P, w)) + q * N
            k = int(np.argmin(t))
            out.append((f, x, k, k == k0, float(t[k0] / t[k] - 1)))
    return out


def _costs(P, w):
    m = layouts()["m"]
    xy = [(P[:, u] // 3, P[:, u] % 3) for u in range(9)] + [(np.full(len(P), a), np.full(len(P), b)) for a, b in m.GATE_XY]
    t = np.zeros(len(P))
    for f, i, j, n in m.flow_pairs():
        t += w[f] * n * (np.abs(xy[i][0].astype(int) - xy[j][0]) + np.abs(xy[i][1].astype(int) - xy[j][1]))
    return t


def by_conflict(q: float) -> list:
    """One entry of the conflict matrix changed at a time by the same steps (order 0)."""
    d = layouts()
    m = d["m"]
    P, J, N = zoned()
    k0 = int(np.argmin(J + q * N))
    K, order = m.conflict_K()
    keep, out = m.conflict_K, []
    try:
        for a, b in itertools.combinations(range(6), 2):
            if K[a, b] == 0:
                continue
            for x in factors():
                H = K.copy()
                H[a, b] = H[b, a] = K[a, b] * x
                m.conflict_K = lambda H=H: (H, order)
                k = int(np.argmin(J + q * d["fc"].scores(P)))
                out.append((order[a] + "-" + order[b], x, k, k == k0))
    finally:
        m.conflict_K = keep
    return out


def by_trip(q: float) -> list:
    """One row of the trip table changed by plus and minus one half (crossings use only the
    route, not the number of trips, so N_x stays): first layouts; last row: no reactor trips."""
    d = layouts()
    m = d["m"]
    P, J, N = zoned()
    w = m.weights()
    xy = [(P[:, u] // 3, P[:, u] % 3) for u in range(9)] + [(np.full(len(P), a), np.full(len(P), b)) for a, b in m.GATE_XY]
    part = np.array([w[f] * n * (np.abs(xy[i][0].astype(int) - xy[j][0]) + np.abs(xy[i][1].astype(int) - xy[j][1]))
                     for f, i, j, n in m.flow_pairs()])
    return [int(np.argmin(J + x * r + q * N)) for r in part for x in (-0.5, 0.5)]


def no_reactor(q: float) -> int:
    """First zoned layout when every trip to and from the reactor is removed."""
    d = layouts()
    m = d["m"]
    P, _, _ = zoned()
    keep = m.flow_pairs
    pairs = [t for t in keep() if 0 not in t[1:3]]
    m.flow_pairs = lambda: pairs
    try:
        return int(np.argmin(_costs(P, m.weights()) + q * d["fc"].scores(P)))
    finally:
        m.flow_pairs = keep


# ---- choice 5: heavy route and growth ---------------------------------------------
def route() -> dict:
    M = R("hf.maintenance")
    t = val(34, "vault.wall_concrete.zone_a") / 100
    a = M["corridor_a_m"]
    k = 2 * math.sqrt(2)
    need = lambda L, w, c: (L + 2 * w + 6 * c) / k  # noqa: E731
    yL, yw, pw, c = M["yoke_l_m"], M["yoke_w_m"], M["plug_w_m"], M["clearance_m"]
    return dict(t=t, a=a, c=c, yoke=need(yL, yw, c), plug=need(t, pw, c), c_turn=(k * a - yL - 2 * yw) / 6,
                t_turn=yL + 2 * yw - 2 * pw, need=need, yL=yL, yw=yw, pw=pw, yw_turn=(k * a - 6 * c - yL) / 2, yL_turn=k * a - 6 * c - 2 * yw, per_c=6 / k / 100, reach=lambda b: k * b - 2 * pw - 6 * c)


def growth(change=None, probs=None) -> dict:
    """Expected present value (million) of the added cost of the three ways of Chapter 43."""
    m = load(43, "model")
    base = m.reg
    cost, dem = copy.deepcopy(base("expansion_costs")), copy.deepcopy(base("demand_scenarios"))
    cost.update(change or {})
    P = probs or dict(low=0.25, base=0.5, high=0.25)
    m.reg = lambda n: {"expansion_costs": cost, "demand_scenarios": dem}.get(n) or base(n)
    try:
        return {o: sum(p * m.option_npv(o, s)[0] for s, p in P.items()) / 1e6 for o in ("retrofit", "provision", "modular")}
    finally:
        m.reg = base


def growth_tests() -> list:
    """Each cost input changed alone by the steps; the extra part of the retrofit multiplier
    (above one) is what changes."""
    c = R("ch43.expansion_costs")
    order = sorted(growth(), key=growth().get)
    out = []
    for k in c:
        for f in factors():
            x = 1 + (c[k] - 1) * f if k == "retrofit_multiplier" else c[k] * f
            e = growth({k: x})
            out.append((k, f, sorted(e, key=e.get) == order, e))
    return out


def place_limit(surcharge: float) -> float:
    """Cost today (million) of keeping the modules' place at which modular equals provision."""
    e = growth({"modular_extra_fraction": surcharge})
    return e["provision"] - e["modular"]


def never() -> dict:
    """The three ways if the need never comes: nothing is built, only what was paid beforehand."""
    c = R("ch43.expansion_costs")
    shell = 2 * c["shell_premium_fraction"] * c["expansion_area_per_scanner_m2"] * c["cost_per_m2_gross"] / 1e6
    return dict(retrofit=0.0, provision=shell, modular=0.0)


def with_never(p: float) -> dict:
    """Expected costs when with probability p the need never comes, else the three scenarios."""
    g, n = growth(), never()
    return {k: p * n[k] + (1 - p) * g[k] for k in g}


def closure_pv() -> float:
    """Expected present value (years) of one year of closure per scanner built."""
    m, c = load(43, "model"), R("ch43.expansion_costs")
    H, r = R("ch43.demand_scenarios")["horizon_years"], c["discount_rate"]
    tot = 0.0
    for s, p in dict(low=0.25, base=0.5, high=0.25).items():
        have = 2
        for t in range(H + 1):
            while have < m.scanners_needed(s, t):
                have += 1
                tot += p / (1 + r) ** t
    return tot


def closure_turn() -> float:
    """Loss (million a year) of a closure in the modular way at which it equals provision."""
    return place_limit(R("ch43.expansion_costs")["modular_extra_fraction"]) / closure_pv()


def surcharge_turn() -> float:
    lo, hi = R("ch43.expansion_costs")["modular_extra_fraction"], 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        e = growth({"modular_extra_fraction": mid})
        if e["modular"] < e["provision"]:
            lo = mid
        else:
            hi = mid
    return lo


def disruption_turn() -> float:
    """Yearly loss of works (million) below which the late way is cheaper than the modular one."""
    lo, hi = 0.0, R("ch43.expansion_costs")["disruption_per_year_of_works"]
    for _ in range(50):
        mid = (lo + hi) / 2
        e = growth({"disruption_per_year_of_works": mid})
        if e["retrofit"] < e["modular"]:
            lo = mid
        else:
            hi = mid
    return lo / 1e6


def rework() -> dict:
    """Rework (items) of one decision closed in the concept phase, and the mean of all (Ch 41)."""
    c = R("ch41.phases")
    k = c["names_en"].index("conceptual")
    return dict(mean=val(41, "phases.rework.items_per_decision"), concept=(1 - c["knowledge"][k]) * c["fan_out"][k])


# ---- fragments ----------------------------------------------------------------
def M(x, spec: str = "") -> str:
    return "$" + (format(x, spec) if spec else str(x)) + "$"


def table(head, rows, caption, label, source, align, widths=None) -> str:
    out = [f"<!-- GENERATED by {source}; do not edit. -->", "", "| " + " | ".join(head) + " |",
           "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    attr = "{#" + label + (' tbl-colwidths="[' + ",".join(map(str, widths)) + ']"' if widths else "") + "}"
    return NL.join(out + ["", f": {caption} {attr}", ""])


def write_fragment(name_: str, text: str) -> None:
    with open(os.path.join(ROOT, "chapters", "44", name_), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(text)


def save(name_: str, rep) -> None:
    rep.save(f"companion/ch44/expected/{name_}.txt")
