r"""Chapter 62: what survives a change of the invented inputs?  One section per lesson:
the network (shortening one activity), the shape of the delivery times, ordering several items early
TOGETHER, the sharing contract, the scoring rules, and the cost over the life.
Raw strings only."""
import itertools
import math
import random

import common as c
import model as m
from homayoun.report import Report

REF = tuple(c.A("own_reference")[k] for k in ("price_cu", "delivery_days"))      # the group's own estimate of price (cu) and time (d), made before any bid came
VARY, NV, SEED = c.A("opening")["vary"], 4000, 6238


def jiggle(rnd, x, f):
    return x * (1 + rnd.uniform(-f, f))


def chain(r):
    L0 = m.cpm(c.TASKS)[1]
    rows = []
    for f in VARY:
        rnd = random.Random(SEED)
        less = none = nonadd = 0
        for _ in range(NV):
            t = [(n, jiggle(rnd, d, f), p) for n, d, p in c.TASKS]
            L = m.cpm(t)[1]
            g = L - m.project_length_with(t, "manufacture", -40.0)
            less += g < 39.999
            none += g < 1e-9
            nonadd += (m.cpm(t)[0]["foundation"]["TF"] > 60)
        rows.append([f"{100 * f:.0f} %", less / NV, none / NV, nonadd / NV])
    r.line(f"NETWORK ({L0:.0f} d): 40 d cut from manufacture, all durations changed at once")
    r.table(["change", "gain below 40 d", "gain zero", "foundation TF > 60 d"], rows, ["", ".3f", ".3f", ".3f"])
    r.line()


def forms(r):
    """P(all six by T) and the mean of the later of two, with the SAME mean and sd in four shapes."""
    T0 = c.DL["due_days"]

    def cdf(shape, mean, sd, t):
        if shape == "lognormal":
            s = math.sqrt(math.log(1 + (sd / mean) ** 2))
            return m.lognorm_cdf(t, mean * math.exp(-s * s / 2), s)
        if shape == "normal":
            return m.Phi((t - mean) / sd)
        if shape == "uniform":
            w = sd * math.sqrt(12)
            return min(1.0, max(0.0, (t - mean) / w + 0.5))
        return 0.0 if t < mean - sd else 1 - math.exp(-(t - mean + sd) / sd)   # shifted exponential
    rows = []
    for shape in ("lognormal", "normal", "uniform", "exponential"):
        p, ps = 1.0, []
        for _, med, s in c.ITEMS:
            mean = med * math.exp(s * s / 2)
            sd = mean * math.sqrt(math.exp(s * s) - 1)
            ps.append(cdf(shape, mean, sd, T0))
            p *= ps[-1]
        q, D = c.CC["q_shock"], c.CC["shock_days"]
        a = b = 1.0
        prod = 1.0
        for _, med, s in c.ITEMS:
            mean = med * math.exp(s * s / 2)
            sd = mean * math.sqrt(math.exp(s * s) - 1)
            x, y = cdf(shape, mean, sd, T0), cdf(shape, mean, sd, T0 - D)
            a, b, prod = a * x, b * y, prod * ((1 - q) * x + q * y)
        # later of two equal items, mean 1, sd 0.25: excess in units of the sd
        h, e = 0.001, 0.0
        for i in range(4000):
            F = cdf(shape, 1.0, 0.25, (i + .5) * h)
            e += (F - F * F) * h
        rows.append([shape, p, min(ps), (1 - q) * a + q * b, prod, e / 0.25])
    r.line("SHAPE of the delivery time, same mean and same sd (six items, 260 d)")
    r.table(["shape", "all six", "worst", "joint", "product", "later of 2 (sd)"], rows, [""] + [".3f"] * 5)
    r.line()


def early(r):
    """All five items together: the opening waits for the LATEST of them (A-1221)."""
    LL, cd = c.LL, c.CH["delay_cost_cu_per_day"]

    def best(items, need, wait, car, day):
        late = [max(0.0, wait - (need - it[4])) for it in items]
        rest = [max(0.0, it[4] - need) for it in items]        # still late when ordered on day zero
        cost = [it[2] * it[3] + it[1] * car * wait / 365.0 for it in items]
        out = []
        for s in itertools.product((0, 1), repeat=len(items)):
            slip = max(y if e else l for l, y, e in zip(late, rest, s))
            out.append((sum(x for x, e in zip(cost, s) if e) + day * slip, s, slip))
        single = tuple(int(day * (l - y) > x) for l, y, x in zip(late, rest, cost))
        d = {s: (v, sl) for v, s, sl in out}
        return min(out), single, d, late, cost
    IT = LL["items"]
    b, single, d, late, cost = best(IT, LL["need_day"], LL["freeze_day"], LL["carry_rate_per_year"], cd)
    r.line("ORDER EARLY, five items that all have to be there (cu)")
    r.table(["item", "late if waits", "worth alone", "cost early"],
            [[it[0], l, cd * l, x] for it, l, x in zip(IT, late, cost)], ["", ".0f", ".2f", ".2f"])
    rows = [["nobody early", (0,) * 5], ["each judged alone", single], ["everybody early", (1,) * 5], ["cheapest of the 32 sets", b[1]]]
    r.table(["choice", "early set", "slip d", "total cost"],
            [[n, "".join(it[0][-1] for it, e in zip(IT, s) if e) or "-", d[s][1], d[s][0]] for n, s in rows], ["", "", ".0f", ".2f"])
    for day in (0.05, 0.12, 0.20, 0.30, 0.40):
        bb = best(IT, LL["need_day"], LL["freeze_day"], LL["carry_rate_per_year"], day)
        r.line(f"  day worth {day:.2f} cu: each alone {''.join(i[0][-1] for i, e in zip(IT, bb[1]) if e) or '-'} costs {bb[2][bb[1]][0]:.2f}, best {''.join(i[0][-1] for i, e in zip(IT, bb[0][1]) if e) or '-'} costs {bb[0][0]:.2f}")
    rows = []
    for f in VARY:
        rnd = random.Random(SEED)
        worse = zero = middle = short = 0
        for _ in range(NV):
            it2 = [[it[0], jiggle(rnd, it[1], f), jiggle(rnd, it[2], f), jiggle(rnd, it[3], f), jiggle(rnd, it[4], f)] for it in IT]
            bb = best(it2, LL["need_day"], jiggle(rnd, LL["freeze_day"], f), jiggle(rnd, LL["carry_rate_per_year"], f), jiggle(rnd, cd, f))
            worse += bb[2][bb[1]][0] > bb[0][0] + 1e-9
            zero += bb[0][1] == (0,) * 5
            lt = bb[3]
            o = sorted((i for i in range(5) if lt[i] > 0), key=lambda i: -lt[i])
            cuts = [tuple(int(i in o[:k]) for i in range(5)) for k in range(len(o) + 1)]
            middle += bb[0][1] not in ((0,) * 5, cuts[-1])
            short += min(bb[2][s][0] for s in cuts) < bb[0][0] + 1e-9
        rows.append([f"{100 * f:.0f} %", worse / NV, zero / NV, middle / NV, short / NV])
    r.line("no cap on delivery times; short way = latest first, one more each time")
    r.table(["change", "alone dearer", "best: nobody", "best: middle", "short way best"], rows, ["", ".3f", ".3f", ".3f", ".3f"])
    o = sorted((i for i in range(5) if late[i] > 0), key=lambda i: -late[i])
    for k in range(len(o) + 1):
        s = tuple(int(i in o[:k]) for i in range(5))
        r.line(f"  short way, early {''.join(IT[i][0][-1] for i in o[:k]) or '-'}: slip {d[s][1]:.0f} d, cost {d[s][0]:.2f} cu")
    h8 = 8 * c.BD["downtime_cu_per_h"]
    b8 = best(IT, LL["need_day"], LL["freeze_day"], LL["carry_rate_per_year"], h8)
    r.line(f"day = 8 h of lost operation, {h8:.2f} cu: nobody {b8[2][(0,) * 5][0]:.2f}, four early {b8[0][0]:.2f} cu")
    r.line()


def contract(r):
    CT = c.CT
    rows = []
    for f in VARY:
        rnd = random.Random(SEED)
        inside = big = lump = 0
        for _ in range(NV):
            k, rho, s = jiggle(rnd, CT["k_effort"], f), jiggle(rnd, CT["rho_risk"], f), jiggle(rnd, CT["sigma"], f)
            u = m.best_share(k, rho, s)
            g1 = m.owner_cost(1.0, 100.0, s, k, rho) - m.owner_cost(u, 100.0, s, k, rho)
            g0 = m.owner_cost(0.0, 100.0, s, k, rho) - m.owner_cost(u, 100.0, s, k, rho)
            inside += 0 < u < 1
            big += g1 < 1.0
            lump += g0 > g1
        rows.append([f"{100 * f:.0f} %", inside / NV, big / NV, lump / NV])
    r.line("CONTRACT: best share strictly between the ends; gain against a fixed price")
    r.table(["change", "0 < u* < 1", "gain on fixed < 1 cu", "fixed beats cost-plus"], rows, ["", ".3f", ".3f", ".3f"])
    r.kv("best share, buyer dislikes spread as much", m.best_share_both(CT["k_effort"], CT["rho_risk"], CT["rho_risk"], CT["sigma"]), ".3f")
    r.kv("the same when effort saves nothing", m.best_share_both(1e9, CT["rho_risk"], CT["rho_risk"], CT["sigma"]), ".3f")
    r.line("aversion rho, best share u*, owner cost at u = 1 and u = 0")
    r.table(["rho", "u*", "fixed price", "at u*", "cost-plus"],
            [[x, m.best_share(CT["k_effort"], x, CT["sigma"]), m.owner_cost(1, 100, CT["sigma"], CT["k_effort"], x),
              m.owner_cost(m.best_share(CT["k_effort"], x, CT["sigma"]), 100, CT["sigma"], CT["k_effort"], x), m.owner_cost(0, 100, CT["sigma"], CT["k_effort"], x)]
             for x in (0.0, 0.005, 0.01, 0.02, 0.0222222, 0.05)], [".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line()


def bids(r):
    BD = c.BD
    T = c.WI["extra_bidder"]
    w = BD["weights"]

    def total(rule, price, tech, days, rec):
        if rule == "ratio":
            return m.weighted([m.score_price_ratio(price), tech, m.score_min_better(days), rec], w)
        if rule == "minmax":
            return m.weighted([m.score_price_minmax(price), tech, m.score_price_minmax(days), rec], w)
        return m.weighted([[100.0 * REF[0] / p for p in price], tech, [100.0 * REF[1] / d for d in days], rec], w)
    r.line("SCORES: Q and S before and after bid T, three rules (all criteria by the rule)")
    rows = []
    for rule in ("ratio", "minmax", "fixed"):
        a = total(rule, BD["price"], BD["technical"], BD["delivery_days"], BD["record"])
        b = total(rule, BD["price"] + [T[1]], BD["technical"] + [T[2]], BD["delivery_days"] + [T[3]], BD["record"] + [T[4]])
        rows.append([rule, a[1], a[3], b[1], b[3], b[4]])
    r.table(["rule", "Q", "S", "Q with T", "S with T", "T"], rows, ["", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line("total score: ratio to the best; best 100, worst 0; own reference")
    r.table(["rule"] + BD["names"], [[u] + total(u, BD["price"], BD["technical"], BD["delivery_days"], BD["record"]) for u in ("ratio", "minmax", "fixed")], [""] + [".2f"] * 4)

    def by_ref(p):
        return m.weighted([[100.0 * p / x for x in BD["price"]], BD["technical"], [100.0 * REF[1] / x for x in BD["delivery_days"]], BD["record"]], w)
    r.kv("reference price at which Q and S tie", m.solve_bisect(lambda p: by_ref(p)[1] - by_ref(p)[3], 20.0, 200.0), ".2f", "cu")
    r.kv("reference 80: Q and S", " ".join(f"{by_ref(80.0)[i]:.2f}" for i in (1, 3)))
    p = [100.0 * min(BD["price"]) / x for x in BD["price"]]
    p2 = [100.0 * T[1] / x for x in BD["price"]]
    r.kv("price points Q - S, before", p[1] - p[3], ".3f").kv("price points Q - S, with T", p2[1] - p2[3], ".3f")
    lo = next(x / 100 for x in range(8800, 100, -1) if (lambda v: v[3] > v[1])(total("ratio", BD["price"] + [x / 100], BD["technical"] + [50], BD["delivery_days"] + [400], BD["record"] + [40])))
    r.kv("price of T below which S passes Q", lo, ".2f", "cu")
    rows = []
    for rule in ("ratio", "minmax", "fixed"):
        res = []
        for f in VARY:
            rnd = random.Random(SEED)
            flip = 0
            for _ in range(NV):
                J = [[jiggle(rnd, x, f) for x in BD[k]] for k in ("price", "technical", "delivery_days", "record")]
                a = total(rule, *J)
                b = total(rule, J[0] + [min(J[0]) * 0.9], J[1] + [50.0], J[2] + [400.0], J[3] + [40.0])
                fa, fb = max(range(4), key=lambda i: a[i]), max(range(4), key=lambda i: b[i])
                flip += fa != fb and max(b[:4]) > b[4]
            res.append(flip / NV)
        rows.append([rule] + res)
    r.line("share of random tenders in which a LOSING cheap fifth bid changes the winner")
    r.table(["rule", "10 %", "25 %", "50 %"], rows, ["", ".3f", ".3f", ".3f"])
    r.line()


def life(r):
    BD, MS = c.BD, c.TC["payment_milestones"]
    rows = []
    for f in VARY:
        rnd = random.Random(SEED)
        diff = 0
        for _ in range(NV):
            pr = [jiggle(rnd, x, f) for x in BD["price"]]
            an = [jiggle(rnd, BD["opex_per_year"][i], f) + jiggle(rnd, BD["spares_per_year"][i], f) + jiggle(rnd, BD["downtime_h_per_year"][i], f) * BD["downtime_cu_per_h"] for i in range(4)]
            t = [m.tco(pr[i], MS, an[i], 20, 0.06, c.OPEN_YEARS) for i in range(4)]
            diff += t.index(min(t)) != pr.index(min(pr))
        rows.append([f"{100 * f:.0f} %", diff / NV])
    r.line("LIFE: cheapest to buy is not the cheapest to own (four bids, 6 %)")
    r.table(["change", "share"], rows, ["", ".3f"])
    a = m.annuity_factor(0.06, 20)
    r.kv("present value of 1 cu a year, 20 a, 6 %", a, ".3f")
    r.kv("price difference S - Q, discounted payments", 9 * m.tco(1.0, MS, 0.0, 20, 0.06), ".3f", "cu")
    r.kv("running difference Q - S", 7.15 - 6.10, ".2f", "cu/a")
    r.kv("years needed to pay back 9 cu, no discount", 9 / 1.05, ".2f", "a")
    r.kv("opening after the contract", c.OPEN_YEARS, ".4f", "a")
    r.table(["bid", "6 %", "12 %", "6 %, 5 years"], [[BD["names"][i], c.life_cost(i, .06), c.life_cost(i, .12), c.life_cost(i, .06, 5)] for i in range(4)], ["", ".2f", ".2f", ".2f"])
    tie = m.solve_bisect(lambda x: c.life_cost(3, x) - c.life_cost(1, x), 0.0, 0.5)
    r.kv("real rate at which S and Q tie", tie, ".4f").kv("the same as a nominal rate, 5 % inflation", (1 + tie) * 1.05 - 1, ".4f")


def lots(r):
    """What a clean sample says about ITS OWN lot when defects are clustered between lots (A-1231)."""
    n, icc = 45, 0.20
    a, b = m.beta_params(0.05, icc)
    r.line("CLUSTERED LOTS: mean 5 %, correlation 0.20, 45 clean pieces at random")
    r.kv("P(no defect), every lot at 5 %", .95 ** n, ".3f").kv("P(no defect), clustered", m.betabinom_cdf(0, n, a, b), ".3f")
    rnd = random.Random(SEED)
    N, tot, clean, few, s1, sel, hit = 400, 200000, 0, 0, 0.0, 0, 0
    post = []
    for _ in range(tot):
        p = rnd.betavariate(a, b)
        few += p < 0.005
        if rnd.random() < (1 - p) ** n:
            clean += 1
            s1 += p
            post.append(p)
    post.sort()
    r.kv("lots with a share below 0.5 %", few / tot, ".3f").kv("mean share of THIS lot after 45 clean", s1 / clean, ".4f")
    r.kv("  exact a/(a+b+45)", a / (a + b + n), ".4f").kv("  95 % upper value", post[int(.95 * len(post))], ".4f")
    r.kv("mean share of any OTHER lot", 0.05, ".2f")
    for _ in range(400000):                                # whole lots with exactly 40 bad of 400, drawn at random
        sel += 1
        hit += min(rnd.sample(range(N), n)) >= 40 if sel <= 40000 else 0
        if sel == 40000:
            break
    r.kv("lot, 40 bad of 400: P(45 clean)", hit / sel, ".4f").kv("  exact, without replacement", m.accept_prob_lot(N, 40, n, 0), ".4f")
    r.line("plans by hand, Poisson: n p1 at most (0.05), n p2 at least (0.10)")
    lim = [[k, m.solve_bisect(lambda x: m.pois_cdf(k, x) - .95, 0.0, 30.0), m.solve_bisect(lambda x: m.pois_cdf(k, x) - .10, 0.0, 30.0)] for k in range(5)]
    r.table(["c", "n p1 <=", "n p2 >="], lim, [".0f", ".2f", ".2f"])
    r.line()


def audits(r):
    QL = c.QL
    r.line("AUDIT: share of the unfit among those that passed (A-1230)")
    rows = []
    for nm, seen, s in (("second audit independent", 1.0, QL["s_reject_bad"]), ("the 30 % never looked at", QL["s_reject_bad"], 1.0)):
        v = [m.pass_unfit(QL["pi_bad"], seen, s, QL["f_reject_good"], k) for k in (1, 2)]
        rows.append([nm] + [x / (x + y) for x, y in v] + [v[1][0], v[1][1]])
    r.table(["case", "one audit", "two audits", "unfit in", "fit in"], rows, ["", ".4f", ".4f", ".3f", ".3f"])
    r.line()


def main(save=False):
    r = Report()
    for f in (chain, forms, early, contract, bids, life, lots, audits):
        f(r)
    r.save(c.out("l_firm")) if save else print(r.text())


if __name__ == "__main__":
    main(True)
