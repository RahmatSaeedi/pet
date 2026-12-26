r"""How far does the answer of the puzzle of Chapter 61 stand?  Random cases, exact expectations (no noise from counting trips).
Part 1  the margin as activity (`more`) against the margin as minutes (`early`): a theorem, so only its conditions are checked.
Part 2  one van with a margin (`early`) against two vans (`two`): a finding; the share of cases is printed, cases with equal losses are left out.
Part 3  other candidates for a puzzle, among them the order of stops.
Raw strings only.  Run from the project root: python -X utf8 companion/ch61/robust.py"""
import itertools
import math

import numpy as np

import common as c
import puzzle as z

rng = np.random.default_rng(6161)
N = 4000


def draw():
    k = int(rng.integers(2, 5))                                      # number of different delays beside "on time"
    late = rng.uniform(0.05, 0.6)
    med, sig = rng.uniform(8, 50), rng.uniform(0.3, 1.1)             # long tail to the right
    d = np.sort(np.exp(math.log(med) + sig * rng.standard_normal(k)))
    w = rng.dirichlet(np.ones(k)) * late
    q = dict(road=rng.uniform(20, 200), prep=rng.uniform(10, 45), gap=rng.uniform(12, 45), n=int(rng.integers(3, 11)),
             dose=250.0, T=float(rng.choice([67.8, 109.77, 109.77, 762.0])), margin=rng.uniform(5, 45))
    q["lead"] = q["margin"]                                          # joined plan: the first vial leaves as much earlier as the one van
    return q, [0.0] + list(d), [1 - late] + list(w)


if __name__ == "__main__":
    r = c.Report()
    V = {}
    r.line("Part 1: the same margin, once as activity, once as minutes")
    worst, less = 0.0, 0
    for _ in range(N):
        q, d, w = draw()
        t = z.table(q, d, w)
        worst = max(worst, abs(t["more"][0] - t["early"][0]))
        less += t["early"][1] <= t["more"][1] + 1e-9
    r.kv("largest difference in lost appointments", worst, ".1e")
    r.kv("cases where minutes never make patients wait more", 100 * less / N, ".1f", "%")
    V["part1"] = dict(worst=worst, less=less / N)

    r.line("Part 2: one van with the margin against two vans, by the share of days with a common cause; and the joined plan (first vial for half of the patients leaves the same margin earlier) on the same draws")
    V["part2"] = {}
    for bs in (0.0, 0.1, 0.25, 0.5, 1.0):
        two = one = same = 0
        jw = jl = 0
        less_a = []
        for _ in range(N):
            q, d, w = draw()
            t = z.table(q, d, w, bs)
            a, b = t["early"][0], t["two"][0]
            if abs(a - b) < 1e-6:
                same += 1
            elif b < a:
                two += 1
            else:
                one += 1
            jw += t["joined"][0] < a - 1e-6
            jl += t["joined"][0] > a + 1e-6
            _, a1, a2 = z.joined(q)
            less_a.append((a1 + a2) / z.need(q) - 1 < 2 ** (q["margin"] / q["T"]) - 1)
        V["part2"][str(bs)] = dict(two=two / max(1, two + one), same=same / N, n=two + one, joined_fewer=jw / N, joined_more=jl / N, joined_less_activity=sum(less_a) / N)
        r.kv(f"   joined plan against the margin: fewer; equal; more", f"{100 * jw / N:.1f}; {100 * (1 - (jw + jl) / N):.1f}; {100 * jl / N:.1f} % of {N}; less activity in {100 * sum(less_a) / N:.0f} %", "", "")
        r.kv(f"common share {bs}: two vans lose fewer", 100 * two / max(1, two + one), ".0f", f"% of {two + one}; equal in {same}")
    r.line("The same, by the size of the margin (common share 0.25)")
    for lo, hi in ((5, 15), (15, 30), (30, 45)):
        two = one = 0
        for _ in range(N):
            q, d, w = draw()
            q["margin"] = rng.uniform(lo, hi)
            t = z.table(q, d, w, 0.25)
            a, b = t["early"][0], t["two"][0]
            two += b < a - 1e-6
            one += a < b - 1e-6
        V["part2"][f"m{lo}_{hi}"] = two / (two + one)
        r.kv(f"margin {lo} to {hi} min: two vans lose fewer", 100 * two / (two + one), ".0f", f"% of {two + one}")

    r.line("Part 3a: order of stops, one van, activity at leaving as the cost")
    ok = {"nearest": 0, "largest": 0, "weight": 0}
    extra = {"nearest": [], "largest": [], "weight": []}
    M = 3000
    lamT = math.log(2) / c.T_F_MIN
    for _ in range(M):
        n = 4
        ang, rad = rng.uniform(0, 2 * math.pi, n), rng.uniform(15, 90, n)
        xy = np.c_[rad * np.cos(ang), rad * np.sin(ang)]
        a = rng.integers(2, 11, n).astype(float)

        def cost(o):
            t, p, s = 0.0, np.zeros(2), 0.0
            for i in o:
                t += float(np.hypot(*(xy[i] - p)))
                s += a[i] * math.exp(lamT * t)
                t += 10.0
                p = xy[i]
            return s
        best = min(cost(o) for o in itertools.permutations(range(n)))
        def nearest():
            left, p, o = set(range(n)), np.zeros(2), []
            while left:
                i = min(left, key=lambda j: float(np.hypot(*(xy[j] - p))))
                o.append(i); left.remove(i); p = xy[i]
            return o
        for nm, o in (("nearest", nearest()), ("largest", list(np.argsort(-a))),
                      ("weight", list(np.argsort(-a / (1 - np.exp(-lamT * rad)))))):
            e = cost(o) / best - 1
            ok[nm] += e < 1e-9
            extra[nm].append(e)
    for nm in ok:
        V["stop_" + nm] = (ok[nm] / M, float(np.mean(extra[nm])), float(np.quantile(extra[nm], 0.95)))
        r.kv(f"{nm} first is best", 100 * ok[nm] / M, ".0f", f"% ; mean extra {100 * np.mean(extra[nm]):.1f} %, 95th {100 * np.quantile(extra[nm], .95):.0f} %")
    r.line("Part 3b: twice the activity buys one half-life, whatever the road and the number of patients")
    q2 = dict(z.BASE, margin=c.T_F_MIN)
    r.kv("factor of a margin of one half-life", 2 ** (q2["margin"] / q2["T"]), ".3f")
    r.line("Part 4: the range of the margin decides the first row of part 2 (common share 0)")
    for lo, hi in ((5, 25), (5, 45), (5, 90)):
        two = one = 0
        for _ in range(N):
            q, d, w = draw()
            q["margin"] = q["lead"] = rng.uniform(lo, hi)
            t = z.table(q, d, w, 0.0)
            two += t["two"][0] < t["early"][0] - 1e-6
            one += t["early"][0] < t["two"][0] - 1e-6
        V["part2"][f"range{lo}_{hi}"] = two / (two + one)
        r.kv(f"margin {lo} to {hi} min: two vans lose fewer", 100 * two / (two + one), ".0f", f"% of {two + one}")
    r.save(c.out("robust"))
    c.save_values("robust", V)
