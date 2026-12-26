r"""Chapter 62, the answer of the opening puzzle told in DAYS of the start of the installation, and how
much of it depends on the shape of the delay.  Same two worlds as l_puzzle.py (A-1237), any standard
shape (mean 0, sd 1) in place of the normal one.  Shape and all inputs are also varied together.
Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report
from l_puzzle import BASE, P, vary


def _lognormal(s):
    """Distribution function of a lognormal shifted and scaled to mean 0 and sd 1."""
    mean, sd = math.exp(s * s / 2), math.exp(s * s / 2) * math.sqrt(math.exp(s * s) - 1)
    return lambda z: m.lognorm_cdf(mean + sd * z, 1.0, s) if mean + sd * z > 0 else 0.0


def _t3(z):
    x = z * math.sqrt(3.0)                                  # Student t with 3 degrees has variance 3
    return 0.5 + (math.atan(x / math.sqrt(3)) + (x / math.sqrt(3)) / (1 + x * x / 3)) / math.pi


SHAPES = {
    "normal": m.Phi,
    "exponential": lambda z: 0.0 if z <= -1 else 1 - math.exp(-(z + 1)),
    "uniform": lambda z: min(1.0, max(0.0, z / math.sqrt(12) + 0.5)),
    "exponential, mirrored": lambda z: 1.0 if z >= 1 else math.exp(z - 1),
    "Student t, 3 degrees": _t3,
    "lognormal, log-sd 0.3": _lognormal(0.3),
    "lognormal, log-sd 0.8": _lognormal(0.8),
}


def world(F, n, late, sd, q, D, x, harbour, days=True):
    """All results for one world: plan margin a with the record fixed, then each remedy."""
    qq = q if harbour else 0.0
    a = m.solve_bisect(lambda y: (1 - qq) * F(y / sd) + qq * F((y - D) / sd) - (1 - late), -10 * sd, 40 * sd + D, tol=1e-7, it=60)

    def on(b, k, w=qq):
        return (1 - w) * F(b / sd) ** k + w * F((b - D) / sd) ** k

    def delay(b, k, w=qq, h=2.0):
        """Mean of max(0, last arrival - day of installation); midpoint rule, stops in the tail."""
        s, t = 0.0, h / 2
        while t < 60 * sd + D:
            y = 1 - on(b + t, k, w)
            s += y * h
            if y < 1e-5:
                break
            t += h
        return s
    half = max(1, n // 2)
    o = dict(margin=a, p_open=F(a / sd), p_closed=F((a - D) / sd), all=on(a, n), one=on(a, n - 1), merged=on(a, half),
             earlier=on(a + x, n), second=on(a, n, 0.0), over30=1 - on(a + 30, n), over60=1 - on(a + 60, n))
    if days:
        o.update(d=delay(a, n), d_earlier=delay(a + x, n), d_second=delay(a, n, 0.0), d_both=delay(a + x, n, 0.0),
                 d_one=delay(a, n - 1), d_merged=delay(a, half))
    return o


def dose(F, harbour):
    """Days of earlier ordering that equal five orders in place of ten."""
    w = world(F, **BASE, harbour=harbour, days=False)
    return m.solve_bisect(lambda x: world(F, **dict(BASE, x=x), harbour=harbour, days=False)["earlier"] - w["merged"], 0.0, 60.0, tol=1e-4, it=40)


CLAIMS = {
    "harbour: all on time more likely": lambda i, h: h["all"] > i["all"] - 1e-9,
    "harbour: earlier > five orders > one perfect": lambda i, h: h["earlier"] > h["merged"] > h["one"],
    "independent: earlier > five orders > one perfect": lambda i, h: i["earlier"] > i["merged"] > i["one"],
    "harbour: earlier > second harbour, on time": lambda i, h: h["earlier"] > h["second"],
    "harbour: one perfect supplier adds below 0.1": lambda i, h: h["one"] - h["all"] < 0.1,
    "harbour: earlier < second harbour, mean delay": lambda i, h: h["d_earlier"] < h["d_second"],
    "harbour: rest after earlier is mostly harbour": lambda i, h: h["d_earlier"] > 2 * h["d_both"],
    "mean delay smaller with the harbour": lambda i, h: h["d"] < i["d"],
    "over 30 d late more likely with the harbour": lambda i, h: h["over30"] > i["over30"],
    "independent: late more likely than on time": lambda i, h: i["all"] < 0.5,
}
N_SHAPE = 1400


def shares():
    names, out = list(CLAIMS), {t: [] for t in CLAIMS}
    fs = list(SHAPES.values())
    for f in P["vary"]:
        rnd = random.Random(P["vary_seed"] + 1)
        cnt = dict.fromkeys(names, 0)
        for j in range(N_SHAPE):
            v = vary(f, rnd)
            F = fs[j % len(fs)]
            a, b = world(F, **v, harbour=False), world(F, **v, harbour=True)
            for t in names:
                cnt[t] += bool(CLAIMS[t](a, b))
        for t in names:
            out[t].append(cnt[t] / N_SHAPE)
    return out


def main(save=False):
    r = Report()
    r.line("Start of the installation, days (A-1237): both worlds, seven shapes of delay")
    W = {s: (world(F, **BASE, harbour=False), world(F, **BASE, harbour=True)) for s, F in SHAPES.items()}
    keys = [("margin of the plan, d", "margin"), ("on time, harbour open", "p_open"), ("on time, harbour closed", "p_closed"),
            ("all ten on time", "all"), (" one perfect", "one"), (" five orders", "merged"), (" 21 d earlier", "earlier"), (" second harbour", "second"),
            ("start over 30 d late", "over30"), ("start over 60 d late", "over60"), ("mean delay, d", "d"), (" one perfect", "d_one"),
            (" five orders", "d_merged"), (" 21 d earlier", "d_earlier"), (" second harbour", "d_second"), (" both", "d_both")]
    for s, (i, h) in W.items():
        r.line(s)
        r.table(["quantity", "independent", "harbour"], [[t, i[k], h[k]] for t, k in keys], ["", ".4f", ".4f"])
    r.line("days of earlier ordering that equal five orders in place of ten")
    r.table(["shape", "independent", "harbour"], [[s, dose(SHAPES[s], False), dose(SHAPES[s], True)] for s in ("normal", "exponential")], ["", ".1f", ".1f"])
    bad = dict(BASE, late=0.3)
    from l_puzzle import world as wn
    i, h = wn(**bad, harbour=False), wn(**bad, harbour=True)
    r.line(f"record 0.7: five or more late {i['many']:.3f} (independent), {h['many']:.3f} (harbour)")
    b2 = dict(BASE, q=2 * BASE["q"])
    a0 = wn(**BASE, harbour=True)["margin"]
    from l_puzzle import on_time
    r.line(f"harbour closed twice as often: record kept {wn(**b2, harbour=True)['all']:.3f}, dates kept {on_time(a0, 10, 20.0, b2['q'], 60.0):.3f}")
    r.line(f"short way, closed year: nobody on time: 0.95 x (0.9/0.95)^10 = {0.95 * (0.9 / 0.95) ** 10:.3f}")
    r.line()
    S = shares()
    r.line(f"Shape AND all inputs varied together, {N_SHAPE} cases a column")
    r.table(["statement", "10 %", "25 %", "50 %"], [[t] + v for t, v in S.items()], ["", ".3f", ".3f", ".3f"])
    r.save(c.out("l_shape")) if save else print(r.text())
    return W, S


if __name__ == "__main__":
    main(True)
