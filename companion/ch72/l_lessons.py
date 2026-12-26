r"""Chapter 72: the arithmetic of the ten main and two supplementary lessons, in the order of the chapter."""
import os

import common as c
import model as m


def owner(r):
    I = c.IF["items"]
    r.line("c-owner: items taken by nobody / exactly one / both, of 12")
    for a, b in ((.5, .5), (.7, .7), (.8, .8), (.9, .9), (.95, .95), (.9, .1), (.9, .3), (1., 0.)):
        o = m.owners(a, b)
        r.line(f"  {a:.2f} {b:.2f}: " + "  ".join(f"{x:.4f} ({I * x:.2f})" for x in o))


def vendor(r):
    V = c.VE
    s = V["sd_kW"] / V["assumed_kW"]
    r.line("c-vendor: chance of redoing, expected days")
    tot = 0
    for n, (g, d) in enumerate(zip(V["margin"], V["redo_days"])):
        p = m.p_over(g, s)
        tot += p * d
        r.line(f"  user {n + 1}: margin {g:.2f}  z {g / s:.2f}  p {p:.4f}  days {p * d:.3f}")
    ps = [m.p_over(g, s) for g in V["margin"]]
    r.line(f"  sum {tot:.3f} days; chance that something is redone {max(ps):.4f} (nested events); break-even {tot / V['redo_now_days']:.1f}")
    r.line(f"  median case: no redoing with chance {1 - max(ps):.3f}; worst (all three) {sum(V['redo_days'])} days with chance {min(ps):.4f}")
    late = (V["bound_kW"] / V["assumed_kW"] - 1)
    r.line(f"  duct moved to {V['bound_kW']} but no bound from the maker: {sum(d * m.p_over(max(g, late), s) for g, d in zip(V['margin'], V['redo_days'])):.3f} days")
    r.line(f"  bound kept only with chance q: 0.5 + (1-q) x rest; rest beyond 115: {ps[1] * 20 + ps[2] * 45:.3f} without the promise")
    return tot


def growth(r):
    G = c.GR
    r.line(f"c-scope: sd = 20/{m.Phiinv(.8):.4f} = {c.SD_GROW:.2f}")
    for k in (0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 12):
        left = G["contingency"] - k * G["request"]
        r.line(f"  {k:2d} requests: left {left:3d}  z {left / c.SD_GROW:+.3f}  confidence {m.conf(left, c.SD_GROW):.4f}")
    r.line(f"  each request with its own contingency: 2 x 1.2 = {G['request'] * 1.2:.1f} keeps the confidence only if its sd grows alike; without new spread 2.0 is enough")
    s = sum(G["requests_days"])
    r.line(f"  days: {G['requests_days']} sum {s}, float {G['float_days']}, late {max(0, s - G['float_days'])}")


def assume(r):
    S = c.SU
    due, L0 = m.minutes(S["due"]), S["road_min"] + S["prep_min"]
    r.line(f"d-assume: call by {m.clock(due - L0)} = {S['due']} - {L0} min")
    for k, (t, p, w) in S["offers"].items():
        call = m.minutes(t)
        r.line(f"  {k}: call {t}, lead {p + w}, arrives {m.clock(call + p + w)}; rule {'yes' if call <= due - L0 else 'no'}; need {'yes' if call + p + w <= due else 'no'}; latest call {m.clock(due - p - w)}")


def site(r):
    sd = c.SI["sd"]
    r.line(f"d-site: all {m.quad(sd):.3f}; shares of the squares " + " ".join(f"{s * s / sum(x * x for x in sd):.3f}" for s in sd))
    for nm, x in (("equipment halved", [2, 2, 8]), ("building halved", [4, 1, 8]), ("ground halved", [4, 2, 4]), ("equipment zero", [0, 2, 8]), ("equipment and building zero", [0, 0, 8])):
        r.line(f"  {nm}: {m.quad(x):.3f}")
    r.line(f"  fully together: {sum(sd)}; ground halved {4 + 2 + 4}; equipment halved {2 + 2 + 8}")
    r.line(f"  ground halved takes off {m.quad(sd) - m.quad([4, 2, 4]):.2f} = {100 * (1 - m.quad([4, 2, 4]) / m.quad(sd)):.1f} % (independent); {sum(sd) - 10} = {100 * (1 - 10 / sum(sd)):.1f} % (fully together)")


def capacity(r):
    D = c.DA
    n, g, s = D["days"], D["good_doses"], D["slots"]
    day = [g] * (n - D["bad_days"]) + [0] * D["bad_days"]
    r.line(f"f-capacity: made {sum(day)}, slots {n * s}, scanned {m.scanned(day, [s] * n)}")
    for nm, dd, ss in (("25 doses on good days", [25] * 9 + [0], [18] * n), ("20 slots", day, [20] * n), ("no bad day, 18 doses", [18] * n, [18] * n), ("half a bad day: 20x9+10", [20] * 9 + [10], [18] * n), ("25 doses and 20 slots", [25] * 9 + [0], [20] * n)):
        r.line(f"  {nm}: made {sum(dd)}, slots {sum(ss)}, scanned {m.scanned(dd, ss)}")


def commission(r):
    P = c.CR["people"]
    b = m.backlog(c.DEMAND, P)
    r.line(f"e-commission: demand {c.DEMAND} sum {sum(c.DEMAND)}; people {P} x 6 = {6 * P}; left over {b}; weeks {len(b)}")
    r.line("  bound " + " ".join(f"{w + sum(c.DEMAND[w:]) / P:.2f}" for w in range(6)) + f"; last week uses {P + 0 if b[-1] else (b[-2])} person-weeks")
    for p in (6, 7, 8, 10):
        r.line(f"  {p} people: weeks {len(m.backlog(c.DEMAND, p))}, left over {m.backlog(c.DEMAND, p)}")
    single = {k: m.backlog(c.CR[k], P) for k in ("tests", "training", "open_items")}
    r.line(f"  each plan alone with 6: {single}")


READ = ("leaving the campus", "arriving", "first injection", "each injection")


def delivery(r=None):
    E = c.DE
    dose, dt, out = c.PZ["dose_MBq"], c.PZ["interval_min"], []
    for nm, before in zip(READ[:3], (E["road_min"] + E["wait_min"], E["wait_min"], 0)):
        a = E["total_MBq"] * 2 ** (-before / c.F18)
        k, left = m.walk(a, [dose] * E["patients"], dt, c.F18)
        out.append((nm, before, a, k, left))
    out.append((READ[3], 0, dose * m.total(E["patients"], dt, c.F18), E["patients"], 0.0))
    if r:
        r.line("f-supply: 1000 MBq, four patients")
        for x in out:
            r.line(f"  {x[0]:20s} {x[1]:3d} min  at first injection {x[2]:7.1f} MBq = {x[2] / dose:.2f} shares; full {x[3]}; left {x[4]:.1f}")
        at0 = dose * m.total(E["patients"], dt, c.F18)
        r.line(f"  4th sentence: {at0:.1f} at the first injection, {at0 * 2 ** (E['wait_min'] / c.F18):.1f} on arrival, {at0 * 2 ** ((E['wait_min'] + E['road_min']) / c.F18):.1f} at departure; every 40 min S4 = {m.total(4, 40, c.F18):.3f}")
        for nm, before in zip(READ[:3], (E["road_min"] + E["wait_min"], E["wait_min"], 0)):
            k, left = m.walk(E["total_MBq"] * 2 ** (-before / 4320), [dose] * 4, dt, 4320)
            r.line(f"  half-life 3 days, {nm}: full {k}, left for the next {left:.1f} MBq = {100 * (1 - left / dose):.1f} % short")
    return out


def copies(r):
    C = c.CO
    for k in range(1, 7):
        r.line(f"  {k} copies: condition kept {C['keep'] ** k:.4f}; of 30 lost {C['numbers'] * (1 - C['keep'] ** k):.1f}")
    q = 1 - C["keep"] ** C["copies"]
    from math import comb
    lost = round(C["numbers"] * q)
    r.line(f"  sample of 5: seen at least once 1 - (1-{q:.3f})^5 = {1 - (1 - q) ** 5:.4f}; from 30 with {lost} lost, without replacement {1 - comb(30 - lost, 5) / comb(30, 5):.4f}")
    r.line(f"  all numbers lose the condition together: mean kept {C['numbers'] * (1 - q):.1f}, a gap is seen with {q:.2f} whatever the sample")
    r.line(f"  Chapter 64 chain 0.996^8 = {.996 ** 8:.4f}; ten times in the life of the campus {.996 ** 80:.4f}")


def detect(r):
    R = c.RE
    p, d, n = R["prior"], R["find"], R["readers"]
    r.line(f"g-detect: prior {p}; same reading: posterior {m.posterior(p, 1.0):.4f}")
    for k in range(1, n + 1):
        r.line(f"  {k} readers who each ask with chance {d}: {m.posterior(p, (1 - d) ** k):.5f}   (faulty sheets signed by all, of 1000: {1000 * p * (1 - d) ** k:.2f})")
    r.line(f"  one reader with a second question: {m.posterior(p, 1 - d):.4f}; four with the same reading: {p}")


def band(r):
    lo, hi = c.BA["low_pct"] / 100, c.BA["high_pct"] / 100
    s = {p: m.sigma_from_band(lo, hi, p) for p in c.BA["readings"]}
    med = ((1 + lo) * (1 + hi)) ** .5
    r.line(f"d-band: median {med:.4f}; sigma " + " ".join(f"{p}: {v:.4f} (z {m.Phiinv((1 + p) / 2):.4f})" for p, v in s.items()) + f" ratio {s[.9] / s[.8]:.4f}")
    for p, v in s.items():
        r.line(f"  read as {p}: chance above +30 % {1 - m.Phi(__import__('math').log(1.3 / med) / v):.3f}; level 0.95 at {med * 2.718281828 ** (v * m.Phiinv(.95)):.3f}; level 0.8 at {med * 2.718281828 ** (v * m.Phiinv(.8)):.3f}")


def wit(r):
    for n in (1, 2, 4, 8, 20, 1000):
        r.line(f"  n {n:4d}: " + "  ".join(f"rho {q}: {m.n_eff(n, q):.3f}" for q in (0, .2, .5, 1)))


Z = (.253, .524, .674, .75, .842, 1, 1.282, 1.5, 1.645, 2, 2.5)


def campus(r):
    """Chapter 69's own reserve (its curve, read, not rebuilt): what is left when the confidence has fallen to one half."""
    with open(os.path.join(c.ROOT, "diagrams", "data", "ch69-contin.csv"), encoding="utf-8") as fh:
        t = {round(float(a), 2): float(b) for a, b in (x.split(",") for x in fh.read().split()[1:])}
    r.line(f"  Chapter 69: reserve at 0.8 {t[.8]:.2f}, at 0.5 {t[.5]:.2f} million units; one half reached with {100 * (1 - t[.5] / t[.8]):.0f} % spent; at the end of its curve {min(t):.2f} with {t[min(t)]:.2f} left")


if __name__ == "__main__":
    r = c.Rep()
    r.line("normal distribution: " + "  ".join(f"{z}: {m.Phi(z):.4f}" for z in Z))
    owner(r)
    vendor(r)
    assume(r)
    site(r)
    growth(r)
    campus(r)
    capacity(r)
    commission(r)
    delivery(r)
    r.line("e-turnover:")
    copies(r)
    detect(r)
    band(r)
    r.line("g-wit:")
    wit(r)
    r.save(c.out("l_lessons"))
