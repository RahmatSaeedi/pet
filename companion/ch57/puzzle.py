r"""The opening puzzle of Chapter 57: one wall, one hole, two people.

Top view.  The source is at the origin; z points out of the cell, x along the wall.  The lead wall
fills z = s ... s + w.  A round hole of radius a is drilled at right angles to it, its axis at x = o.
One person stands in front of the hole (x = o), the other sits at a desk to the side.
Air kerma of a direct ray:  sum of w_i exp(-mu_i L) / r^2,  L = lead on the straight line source -> person.
All kept lines of I-131; mu with coherent scattering, as in l_d.py.  The activity cancels.
Then every invented input is changed alone and all together (10, 25, 50 per cent).
Scattered photons: hole_mc.py.  Raw strings only."""
import json
import math
import os
import random

import numpy as np

import common as c
import model as m
from homayoun.report import ROOT, Report, write_csv

mu = c.mu_total("lead")
kept, _ = c.weights("I-131")
MU = [(w, mu(E)) for E, w in kept]
P0 = dict(s=c.PUZ["source_to_inner_face_m"], w=c.PUZ["wall_mm"] / 1e3, a=c.PUZ["hole_radius_mm"] / 1e3,
          o=c.PUZ["hole_offset_m"], zf=c.PUZ["front_out_m"], zd=c.PUZ["desk_out_m"], xd=c.PUZ["desk_lateral_m"],
          b=c.PUZ["body_half_width_m"], mu=1.0)


def lead_path(q, x, z, hole=True):
    """Metres of lead on the straight line from the source to (x, 0, z)."""
    t = x / z
    k = math.sqrt(1 + t * t)
    lo, hi = q["s"], q["s"] + q["w"]
    air = 0.0
    if hole:
        if abs(t) < 1e-12:
            air = q["w"] if q["o"] < q["a"] else 0.0
        else:
            z1, z2 = sorted(((q["o"] - q["a"]) / t, (q["o"] + q["a"]) / t))
            air = max(0.0, min(hi, z2) - max(lo, z1))
    return (q["w"] - air) * k


def kerma(q, x, z, hole=True):
    L = 100.0 * lead_path(q, x, z, hole)
    return sum(w * math.exp(-u * q["mu"] * L) for w, u in MU) / (x * x + z * z)


def body(q, x, z, hole=True, n=41):
    """Largest and mean value over the width of the body."""
    v = [kerma(q, x + q["b"] * (2 * i / (n - 1) - 1), z, hole) for i in range(n)]
    return max(v), sum(v) / n


def two(q, hole=True):
    """(front, desk), the most irradiated point of each body."""
    return body(q, q["o"], q["zf"], hole)[0], body(q, q["xd"], q["zd"], hole)[0]


def _table():
    """Transmission of a lead path with the scattered photons: sum w B(E, L) exp(-mu L), mu without coherent scattering."""
    import wall_scatter as ws
    g = np.arange(0.0, 60.01, 0.25)
    f = np.array([ws.T_scatter(kept, x) for x in g])
    s = float(np.log(f[-1] / f[-21]) / 5.0)                       # beyond 60 mm: straight tail
    return g, np.log(f), s


GRID, LNF, TAIL = _table()
OFF = np.linspace(-1, 1, 81)


def F(L_mm):
    """kerma behind L mm of lead over the kerma without lead, scattered photons counted (B of an infinite slab)."""
    return np.exp(np.where(L_mm <= GRID[-1], np.interp(L_mm, GRID, LNF), LNF[-1] + TAIL * (L_mm - GRID[-1])))


def paths(q, x, z, hole=True):
    """lead_path for an array x (metres)."""
    t = np.asarray(x) / z
    k = np.sqrt(1 + t * t)
    lo, hi = q["s"], q["s"] + q["w"]
    if not hole:
        return q["w"] * k
    tt = np.where(np.abs(t) < 1e-9, 1e-9, t)
    a, b = (q["o"] - q["a"]) / tt, (q["o"] + q["a"]) / tt
    air = np.maximum(0.0, np.minimum(hi, np.maximum(a, b)) - np.maximum(lo, np.minimum(a, b)))
    return np.maximum(0.0, q["w"] - air) * k


def mean(q, x, z, hole=True):
    """MEASURE OF THE ANSWER: air kerma averaged over the width of the body, scattered photons by build-up factor."""
    xs = x + q["b"] * OFF
    w = np.ones(81); w[0] = w[-1] = 0.5
    return float(np.sum(w / 80 * F(1000 * q["mu"] * paths(q, xs, z, hole)) / (xs * xs + z * z)))


def pair(q, hole=True):
    return mean(q, q["o"], q["zf"], hole), mean(q, q["xd"], q["zd"], hole)


def spot(q, z):
    return (q["o"] - q["a"]) / q["s"] * z, (q["o"] + q["a"]) / (q["s"] + q["w"]) * z


def answer():
    """The answer page: one measure (mean over the width, with scatter)."""
    r, V, q = Report(), {}, P0
    KI = c.BATCH_GBQ["I-131"] * 1000 * c.GK("I-131")
    r.line("Answer of the puzzle: mean over the 40 cm width of the body, with scatter")
    J = json.load(open(os.path.join(ROOT, "companion", "ch57", "expected", "body_mc.json"), encoding="utf-8"))
    H = json.load(open(os.path.join(ROOT, "companion", "ch57", "expected", "hole_mc.json"), encoding="utf-8"))
    rows = []
    for lab in ("drawn", "closed", "double", "facing"):
        f, d = J[lab]["front"], J[lab]["desk"]
        V["mc_" + lab] = [f["direct"] + f["scattered"], d["direct"] + d["scattered"]]
        rows.append([lab, f["direct"], f["scattered"], f["se"], d["direct"], d["scattered"], d["se"]])
    r.table(["Monte Carlo", "front dir", "scat", "s.e.", "desk dir", "scat", "s.e."], rows, ["s", ".3f", ".3f", ".3f", ".3f", ".3f", ".4f"])
    for lab in ("desk+50", "desk-50"):
        d = J["drawn"][lab]
        V["mc_" + lab] = d["direct"] + d["scattered"]
        r.kv(lab + " cm along the wall", V["mc_" + lab], ".3f", "uGy/h")
    dr = J["drawn"]
    V["ratio_width"] = V["mc_drawn"][1] / V["mc_drawn"][0]
    V["trunk"] = [dr[k]["trunk_direct"] + dr[k]["trunk_scattered"] for k in ("front", "desk")]
    V["ratio_trunk"] = V["trunk"][1] / V["trunk"][0]
    hm = [H["hole"][k]["direct"] + H["hole"][k]["scattered"] for k in ("front", "desk")]
    V["ratio_mid"] = hm[1] / hm[0]
    r.kv("desk / front: mean over the width", V["ratio_width"], ".1f")
    r.kv("desk / front: mean over a trunk 40 x 60 cm", f"{V['ratio_trunk']:.1f} ({V['trunk'][1]:.1f} over {V['trunk'][0]:.1f})")
    r.kv("desk / front: middle of the body", f"{V['ratio_mid']:.1f} ({hm[1]:.1f} over {hm[0]:.2f})")
    r.kv("hole's share at the front", 100 * (V["mc_drawn"][0] / V["mc_closed"][0] - 1), ".1f", "%")
    r.line()
    f, d = (KI * v for v in pair(q))
    V["kernel"] = [f, d]
    r.line("Kernel with build-up factors, used below (nothing scattered in the hole)")
    r.kv("front, desk", f"{f:.3f}, {d:.3f}", "", "uGy/h")
    r.line()
    rows = []
    for w in (0.005, 0.006, 0.007, 0.008, 0.009, 0.010, 0.012, 0.015, 0.0175, 0.035, 0.05, 0.07, 0.074, 0.076, 0.1):
        z = {**q, "w": w}
        f, d = (KI * v for v in pair(z))
        a, b = spot(z, q["zd"])
        rows.append([1000 * w, f, d, max(0.0, 100 * (b - a)), d / f])
    r.table(["wall mm", "front", "desk", "spot at desk cm", "ratio"], rows, [".1f", ".3f", ".3f", ".1f", ".2f"])
    lo, hi = 0.001, 0.035
    for _ in range(60):
        mid = (lo + hi) / 2
        a, b = pair({**q, "w": mid})
        lo, hi = (mid, hi) if a > b else (lo, mid)
    V["w_turn_mm"] = 1000 * lo
    V["w_closed_mm"] = 1000 * ((q["o"] + q["a"]) / ((q["o"] - q["a"]) / q["s"]) - q["s"])
    r.kv("front gets more below a wall of", V["w_turn_mm"], ".1f", "mm")
    r.kv("no open line is left from a wall of", V["w_closed_mm"], ".1f", "mm")
    V["spot_cm"] = [100 * (spot({**q, "w": w}, q["zd"])[1] - spot(q, q["zd"])[0]) for w in (q["w"], 2 * q["w"])]
    r.kv("spot at the desk, wall single and double", f"{V['spot_cm'][0]:.1f}, {V['spot_cm'][1]:.1f}", "", "cm")
    r.line()
    keys = [("s", "source to wall"), ("w", "wall"), ("a", "hole radius"), ("o", "hole offset"), ("zf", "front depth"), ("zd", "desk depth"), ("xd", "desk side"), ("b", "body half width"), ("mu", "mu")]
    rows = []
    for k, lab in keys:
        rr = []
        for g in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5):
            z = {**q, k: q[k] * g}
            f, d = pair(z)
            rr.append(d / f if z["zf"] > z["s"] + z["w"] else float("nan"))
        rows.append([lab, *rr]); V["one." + k] = rr
    r.line("desk / front when one input alone is multiplied by:")
    r.table(["input", "0.5", "0.75", "0.9", "1.1", "1.25", "1.5"], rows, ["s"] + [".2f"] * 6)
    r.line()
    rng, rows = random.Random(c.PUZ["seed"]), []
    for u in (0.10, 0.25, 0.50):
        n = win = on = won = 0
        while n < c.PUZ["n_random"]:
            z = {k: q[k] * rng.uniform(1 - u, 1 + u) for k in q}
            if z["zf"] <= z["s"] + z["w"] + 0.05:
                continue
            n += 1
            f, d = pair(z)
            od = paths(z, z["xd"] + z["b"] * OFF, z["zd"]).min() <= 1e-9
            of = paths(z, z["o"] + z["b"] * OFF, z["zf"]).min() <= 1e-9
            win += d > f
            if od and not of:
                on += 1; won += d > f
        rows.append([f"{100 * u:.0f} %", 100 * win / n, 100 * on / n, 100 * won / on])
        V[f"rand{100 * u:.0f}"] = rows[-1][1:]
    r.table(["all inputs within", "desk more %", "condition true %", "desk more, if true %"], rows, ["s", ".1f", ".1f", ".1f"])
    r.save(c.out("answer"))
    # curve of the figure: the chapter's own answer figure keeps the uncollided kerma (ch57-puzzle.csv)
    with open(os.path.join(ROOT, "companion", "ch57", "expected", "answer.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, indent=1, sort_keys=True)


def main():
    r = Report()
    r.line("Puzzle: person in front of the hole, person at a desk to the side (I-131)")
    V = {}
    q = P0
    pts = (("front", q["o"], q["zf"]), ("desk", q["xd"], q["zd"]))
    KI = c.BATCH_GBQ["I-131"] * 1000 * c.GK("I-131")
    r.kv("transmission of the whole wall, perpendicular", 100 * m.transmission(kept, mu, 100 * q["w"]), ".3f", "%")
    V["T_wall_pct"] = 100 * m.transmission(kept, mu, 100 * q["w"])
    for lab, x, z in pts:
        V[lab + ".r"] = math.hypot(x, z)
        V[lab + ".L_mm"], V[lab + ".L0_mm"] = 1000 * lead_path(q, x, z), 1000 * lead_path(q, x, z, False)
        V[lab + ".K"], V[lab + ".K0"] = KI * kerma(q, x, z), KI * kerma(q, x, z, False)
        V[lab + ".max"], V[lab + ".mean"] = (KI * u for u in body(q, x, z))
        r.kv(lab + ": distance", V[lab + ".r"], ".3f", "m")
        r.kv(lab + ": lead on the line, with and without the hole", f"{V[lab + '.L_mm']:.1f}, {V[lab + '.L0_mm']:.1f}", "", "mm")
        r.kv(lab + ": kerma at the middle, with and without the hole", f"{V[lab + '.K']:.3f}, {V[lab + '.K0']:.3f}", "", "uGy/h")
        r.kv(lab + ": body, largest and mean", f"{V[lab + '.max']:.3f}, {V[lab + '.mean']:.3f}", "", "uGy/h")
    V["ratio_mid"] = V["desk.K"] / V["front.K"]
    V["ratio_max"] = V["desk.max"] / V["front.max"]
    r.kv("desk / front, middle of the body", V["ratio_mid"], ".1f")
    r.kv("desk / front, most irradiated point", V["ratio_max"], ".1f")
    t1, t2 = (q["o"] - q["a"]) / q["s"], (q["o"] + q["a"]) / (q["s"] + q["w"])
    V["x_lo"], V["x_hi"] = t1 * q["zd"], t2 * q["zd"]
    r.kv("open rays, slope x/z", f"{t1:.3f} to {t2:.3f}", "")
    r.kv("open spot at the depth of the desk, x", f"{t1 * q['zd']:.3f} to {t2 * q['zd']:.3f}", "", "m")
    r.kv("open spot at the depth of the person in front, x", f"{t1 * q['zf']:.3f} to {t2 * q['zf']:.3f}", "", "m")
    # ---- each cause alone
    r.line()
    ch = [("hole closed", None, False), ("hole in front of the source", dict(o=0.0), True),
          ("desk moved 0.5 m along the wall", dict(xd=q["xd"] + 0.5), True), ("desk moved 0.5 m back, same side", dict(xd=q["xd"] - 0.5), True),
          ("wall twice as thick", dict(w=2 * q["w"]), True),
          ("wall 100 mm", dict(w=0.100), True)]
    rows = [["as drawn", *(KI * v for v in two(q))]]
    for lab, d_, h in ch:
        rows.append([lab, *(KI * v for v in two({**q, **(d_ or {})}, h))])
    for lab, f, k in rows:
        V[lab] = [f, k]
    r.table(["change", "front uGy/h", "desk uGy/h"], rows, ["s", ".3f", ".3f"])
    # ---- one input at a time
    r.line()
    keys = [("s", "source to wall"), ("w", "wall"), ("a", "hole radius"), ("o", "hole offset"), ("zf", "front depth"), ("zd", "desk depth"), ("xd", "desk side"), ("b", "body half width"), ("mu", "mu")]
    rows = []
    for k, lab in keys:
        rr = []
        for f in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5):
            z = {**q, k: q[k] * f}
            if z["zf"] <= z["s"] + z["w"]:
                rr.append(float("nan")); continue
            f_, d_ = two(z)
            rr.append(d_ / f_)
        rows.append([lab, *rr])
        V["one." + k] = rr
    r.line("desk / front when one input alone is multiplied by:")
    r.table(["input", "0.5", "0.75", "0.9", "1.1", "1.25", "1.5"], rows, ["s"] + [".2f"] * 6)
    # ---- all together
    r.line()
    rng = random.Random(c.PUZ["seed"])
    rows = []
    for u in (0.10, 0.25, 0.50):
        n = win = clear = on = win_on = 0
        while n < c.PUZ["n_random"]:
            z = {k: q[k] * rng.uniform(1 - u, 1 + u) for k in q}
            if z["zf"] <= z["s"] + z["w"] + 0.05:
                continue
            n += 1
            f_, d_ = two(z)
            open_d = min(lead_path(z, z["xd"] + z["b"] * (i / 20 - 1), z["zd"]) for i in range(41)) <= 1e-9
            open_f = min(lead_path(z, z["o"] + z["b"] * (i / 20 - 1), z["zf"]) for i in range(41)) <= 1e-9
            win += d_ > f_
            if open_d and not open_f:
                on += 1
                win_on += d_ > f_
        rows.append([f"{100 * u:.0f} %", n, 100 * win / n, 100 * on / n, 100 * win_on / max(on, 1)])
        V[f"rand{100 * u:.0f}"] = rows[-1][1:]
    r.line("all inputs together; open = a clear line reaches the desk, none the front")
    r.table(["width", "runs", "desk more %", "open %", "desk more, when open %"], rows, ["s", "d", ".1f", ".1f", ".2f"])
    r.save(c.out("puzzle"))
    # curve: kerma along the depth of the desk
    out = []
    for i in range(0, 251):
        x = i / 100
        out.append([f"{x:.2f}", f"{math.log10(KI * kerma(q, x, q['zd'])):.4f}", f"{math.log10(KI * kerma(q, x, q['zd'], False)):.4f}"])
    write_csv("diagrams/data/ch57-puzzle.csv", ["x", "hole", "wall"], out)
    with open(os.path.join(ROOT, "companion", "ch57", "expected", "puzzle.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
    answer()
