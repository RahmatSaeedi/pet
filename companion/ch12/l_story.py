"""Chapter 12, rewrite (v5): the numbers and plot data of the main-route
lessons that no earlier program printed.

  puzzle   k = 1.001: prompt neutrons only, average generation, full model
  burst    delayed-neutron rate after a burst of fissions, six groups
           (U-235 thermal, ENDF/B-VIII.0: neutrons are COUNTED here)
  share    each ANL group's part of beta and of sum beta_i/lam_i
  roots    the two one-group roots against reactivity (hand formula, exact)
  parts    the seven terms of the six-group answer to a +0.5 $ step
  critical stable period against reactivity with and without delayed neutrons
  source   rise of a subcritical core with a source after two steps
  mode     the second flux mode after a local disturbance (Ch 12-d, limits)
  euler    explicit and implicit Euler by hand: precursors frozen, +0.5 $
  inhour   the seven branches of the inhour curve on a symmetric log axis
  extra    numbers that a lesson or an example quotes and no other program
           prints (powers after one second, after five prompt time constants)

    python companion/ch12/l_story.py
"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

from common import beta_eff, data, endf8, keepin, hrr, model
from homayoun.report import Report, write_csv
import l_space

OUT = "companion/ch12/expected/l_story.txt"
CSV = "diagrams/data/ch12-"


def puzzle():
    """k = 1.001 for three pictures of the same core."""
    k = hrr()
    rho = 0.001 / 1.001
    gen = 1.0 / k.Lam                                   # generations per second
    prompt = rho * gen                                  # ln of the factor in 1 s, rho/Lambda
    T_avg = model.period_small_rho(rho, k)              # average generation
    T = model.stable_period(rho, k)
    t2 = optimize.brentq(lambda t: model.step_exact(rho, k, [t])[0] - 2.0, 1.0, 200.0)
    n = {t: float(model.step_exact(rho, k, [t])[0]) for t in (0.1, 1.0, 10.0, 60.0)}
    return rho, gen, prompt, T_avg, T, t2, n


def growth_rows():
    """k = 1.001 over two minutes: average generation and the full model."""
    k = hrr()
    rho = 0.001 / 1.001
    T_avg = model.period_small_rho(rho, k)
    t = np.linspace(0.0, 120.0, 241)
    t[1] = 0.05                                         # shows the prompt jump
    return [(a, math.exp(a / T_avg), b, 2.0 ** (a / 10.0) if a <= 20 else float("nan"))
            for a, b in zip(t, model.step_exact(rho, k, t))]


def burst():
    """Share of the delayed neutrons still to come at time t after a burst."""
    k = endf8()
    a = k.b / k.beta
    ts = (1.0, 10.0, 60.0, 120.0, 300.0)
    left = [(t, float(np.sum(a * np.exp(-k.l * t)))) for t in ts]
    med = optimize.brentq(lambda t: np.sum(a * np.exp(-k.l * t)) - 0.5, 0.1, 60.0)
    grid = np.linspace(0.0, 120.0, 481)
    rows = [(t, float(np.sum(a * k.l * np.exp(-k.l * t))),
             *(a * k.l * np.exp(-k.l * t))) for t in grid]
    return k, a, left, med, rows


def share():
    k = hrr()
    s = k.b / k.l
    return [(i + 1, k.l[i], 1.0 / k.l[i], k.b[i] / k.beta, s[i] / s.sum())
            for i in range(k.m)], float(s.sum())


def roots_rows():
    k = hrr()
    rows = []
    for d in np.linspace(-1.5, 1.5, 121):
        w1, w2 = model.one_group_roots(d * k.beta, k.beta, model.one_group_lambda(k), k.Lam)
        rows.append((d, w1, -w2, 1e3 / abs(w2)))
    return rows


def parts():
    k = hrr()
    rho = 0.5 * k.beta
    w, A = model.step_residues(rho, k)
    t = np.logspace(-4, 1, 251)
    rows = [(x, float(np.sum(A * np.exp(w * x))), *(A * np.exp(w * x))) for x in t]
    return w, A, rows


def critical_rows():
    """Stable period with all neutrons, and Lambda/rho if none were delayed."""
    k = hrr()
    rows = []
    for d in np.concatenate([np.linspace(0.02, 0.9, 89), np.linspace(0.905, 1.1, 40),
                             np.linspace(1.11, 1.5, 40)]):
        rho = d * k.beta
        rows.append((d, model.stable_period(rho, k), k.Lam / rho,
                     k.Lam / (rho - k.beta) if d > 1.02 else float("nan")))
    return rows


def source_rows():
    k = hrr()
    q = data.reg("ch12.source_floor_W") * beta_eff()
    n0 = model.source_equilibrium(q, -k.beta)
    y0 = np.concatenate([[n0], k.b * n0 / k.l])
    t = np.linspace(0.0, 800.0, 401)
    t[1] = 0.2
    out = [model.solve(model.step(d * k.beta), k, 800.0, t_eval=t, y0=y0, source=q,
                       rtol=1e-10, atol=1e-20).n / n0 for d in (-0.5, -0.1)]
    return [(a, b, c) for a, b, c in zip(t, *out)]


def mode_rows():
    """Amplitude of the second mode after a step distortion of size one."""
    k = hrr()
    rho2 = l_space.solve()[5]
    t = np.logspace(-5, 2.3, 293)
    return rho2, [(x, abs(float(y))) for x, y in zip(t, model.step_exact(rho2, k, t))]


def frozen(h, steps, implicit=False):
    """Euler steps for dn/dt = (beta/Lam) [(rho$ - 1) n + 1], rho = 0.5 $:
    the precursors are frozen at their critical level."""
    k = hrr()      # Homayoun data set: k.beta = beta_eff, k.Lam = Lambda
    a = k.beta / k.Lam
    n = [1.0]
    for _ in range(steps):
        n.append((n[-1] + h * a) / (1.0 + 0.5 * a * h) if implicit
                 else n[-1] + h * a * (1.0 - 0.5 * n[-1]))
    return n


U0 = 0.005                                              # 1/s, linear below this


def slog(w):
    """Symmetric logarithm of omega: the axis of the inhour figure."""
    return math.copysign(math.log10(1.0 + abs(w) / U0), w)


def inhour_rows(top=4.2):
    """rho/beta against the symmetric logarithm of omega, one block per
    branch; a nan row separates the blocks."""
    k = hrr()
    edges = [-5.0] + [slog(-x) for x in sorted(k.l, reverse=True)] + [3.4]
    rows = []
    for lo, hi in zip(edges, edges[1:]):
        # points crowd towards both ends, where the poles are
        for u in lo + (hi - lo) * 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 402)))[1:-1]:
            w = math.copysign(U0 * (10.0 ** abs(u) - 1.0), u)
            d = float(model.rho_of_omega(w, k)) / k.beta
            if abs(d) <= top:
                rows.append((u, d))
        rows.append((hi, float("nan")))
    return rows


def root_search(steps=4):
    """omega_1 at +0.5 $ by a straight line between two points. The third guess
    uses the two first guesses, the fourth one 0.1 and the third; after that
    always the two latest. Guesses are rounded as a reader would write them."""
    k = hrr()

    def rho(w):
        return float(model.rho_of_omega(w, k)) / k.beta
    ws = [float(x) for x in data.reg("ch12.root_search_guesses")]
    for j in range(steps):
        a, b = {0: (0, 1), 1: (0, 2)}.get(j, (len(ws) - 2, len(ws) - 1))
        x = ws[a] + (ws[b] - ws[a]) * (0.5 - rho(ws[a])) / (rho(ws[b]) - rho(ws[a]))
        ws.append(round(x, 3 if j == 0 else 4))
    return [(w, rho(w)) for w in ws]


def extra(r):
    k = hrr()
    r.line()
    r.line("Powers quoted in lessons and examples (ANL data, no feedback)")
    for d in (0.9, 1.0, 1.1):
        r.kv(f"n(1 s) after +{d} $", float(model.step_exact(d * k.beta, k, [1.0])[0]), ".4g")
    tj = k.Lam / (0.1 * k.beta)
    r.kv("0.9 $: prompt time constant", tj * 1e3, ".2f", "ms")
    r.kv("0.9 $: exact power after 5 time constants",
         float(model.step_exact(0.9 * k.beta, k, [5 * tj])[0]), ".2f")
    for d, t in ((-3.0, 1.0), (0.5, 1.0), (-0.5, 1.0)):
        r.kv(f"n({t:g} s) after {d:+g} $", float(model.step_exact(d * k.beta, k, [t])[0]), ".4f")
    r.line()
    r.line("The root at +0.5 $ by hand: straight line between two points")
    r.table(["omega 1/s", "rho $"], root_search(), [".4f", ".4f"])
    r.line()
    r.line("Stable period against Lambda/rho (no delayed neutrons)")
    rr = []
    for d in (0.1, 0.9, 0.99, 1.0, 1.1, 1.3, 1.5, 2.0):
        T = model.stable_period(d * k.beta, k)
        rr.append((d, T * 1e3, 1e3 * k.Lam / (d * k.beta), T * d * k.beta / k.Lam))
    r.table(["rho $", "T ms", "Lambda/rho ms", "ratio"], rr, [".2f", ".4g", ".3g", ".3g"])
    r.line()
    r.kv("lethargy 2 to 0.5 MeV over 2 MeV to 0.625 eV", math.log(4.0)
         / math.log(2.0e6 / 0.625), ".3f")
    for d in (-10.0, -3.0, 0.05, 0.1, 0.15):
        r.kv(f"1/omega_1 at {d:+g} $", 1.0 / model.inhour_roots(d * k.beta, k)[0], ".2f", "s")
    g = (k.b / k.beta) * np.exp(-k.l * 60.0)
    r.kv("-10 $, 60 s: groups 1 and 2 by hand, over 11", float(g[0] + g[1]) / 11.0, ".5f")
    a = k.Lam / (0.35 * k.beta)
    r.kv("1.35 $: prompt period", a * 1e3, ".1f", "ms")
    r.kv("delay factor exp(25 ms/period)", math.exp(0.025 / a), ".2f")


def main():
    r = Report()
    rho, gen, lnf, T_avg, T, t2, n = puzzle()
    r.line("k = 1.001 in the benchmark LEU core (ANL data, no feedback)")
    r.kv("rho", rho, ".4e")
    r.kv("rho in book dollars", rho / beta_eff(), ".4f", "$")
    r.kv("generations per second", gen, ".0f")
    r.kv("prompt only: ln of the factor in 1 s", lnf, ".3f")
    r.kv("prompt only: factor in 1 s", math.exp(lnf), ".2e")
    r.kv("average generation: period", T_avg, ".2f", "s")
    r.kv("full model: stable period", T, ".3f", "s")
    r.kv("full model: doubling time T ln 2", T * math.log(2.0), ".2f", "s")
    r.kv("full model: time to the first doubling", t2, ".2f", "s")
    for t, v in n.items():
        r.kv(f"full model: n({t:g} s)", v, ".4f")
    r.kv("prompt jump 1/(1 - rho$)", 1.0 / (1.0 - rho / beta_eff()), ".4f")
    w, A = model.step_residues(rho, hrr())
    r.kv("slope rho'(omega_1)", model.drho_domega(w[0], hrr()), ".4e", "s")
    r.kv("coefficient of the growing term, A_1", A[0], ".4f")
    r.kv("A_1 exp(60 s / T)", A[0] * math.exp(60.0 * w[0]), ".3f")
    r.kv("jump times exp(1 s / T)", math.exp(w[0]) / (1.0 - rho / beta_eff()), ".3f")
    r.kv("jump times exp(60 s / T)", math.exp(60.0 * w[0]) / (1.0 - rho / beta_eff()), ".2f")
    write_csv(CSV + "growth.csv", ["t", "avg", "full"], [x[:3] for x in growth_rows()])

    k, a, left, med, rows = burst()
    r.line()
    r.line("Burst of U-235 thermal fissions (ENDF/B-VIII.0): delayed neutrons")
    r.table(["t s", "still to come"], left, [".0f", ".4f"])
    r.kv("half of them have come after", med, ".2f", "s")
    r.kv("mean delay", model.mean_delay(k), ".2f", "s")
    r.kv("share of groups 1 and 2", float(a[0] + a[1]), ".3f")
    kk = keepin()
    ak = kk.b / kk.beta
    left_k = lambda t: float(np.sum(ak * np.exp(-kk.l * t)))  # noqa: E731
    r.line("the same with Keepin's table (a fit to measured curves)")
    r.table(["a_i", "a_i/lam_i s"], list(zip(ak, ak / kk.l)), [".4f", ".3f"])
    r.kv("mean delay", model.mean_delay(kk), ".2f", "s")
    r.kv("half of them have come after", optimize.brentq(
        lambda t: left_k(t) - 0.5, 0.1, 60.0), ".2f", "s")
    r.kv("share of groups 1 and 2", float(ak[0] + ak[1]), ".3f")
    r.kv("still to come after 60 s", left_k(60.0), ".4f")
    r.kv("still to come after 300 s", left_k(300.0), ".4f")
    for key, name in (("measured", "measured (IAEA 2021)"), ("keepin", "Keepin")):
        e = data.nuclear()["neutron_xs"]["fission"]["U-235"]["delayed_mean_half_life"][key]
        r.kv(f"mean half-life, {name}", e["value"], ".2f", "s")
        r.kv("  as a mean delay, over ln 2", e["value"] / math.log(2.0), ".2f", "s")
    r.kv("mean delay of this set / measured - 1",model.mean_delay(k) * math.log(2.0)
         / data.nuclear()["neutron_xs"]["fission"]["U-235"]["delayed_mean_half_life"]
         ["measured"]["value"] - 1.0, "+.3f")
    write_csv(CSV + "burst.csv", ["t", "sum", "g1", "g2", "g3", "g4", "g5", "g6"], rows)

    sh, tot = share()
    r.line()
    r.line("ANL families: share of beta and of sum beta_i/lam_i")
    r.table(["i", "lam 1/s", "1/lam s", "share beta", "share sum"], sh,
            ["d", ".4f", ".3f", ".4f", ".4f"])
    r.kv("sum beta_i/lam_i", tot, ".5f", "s")
    r.kv("sum/Lambda = precursors per neutron", tot / hrr().Lam, ".0f")

    write_csv(CSV + "onerootsvsrho.csv", ["d", "w1", "w2neg", "tau2ms"], roots_rows())

    w, A, rows = parts()
    r.line()
    r.line("Seven terms of the answer to +0.5 $ (ANL data)")
    r.table(["j", "omega 1/s", "1/|omega| s", "A_j"],
            [(j + 1, w[j], 1.0 / abs(w[j]), A[j]) for j in range(7)],
            ["d", ".5g", ".4g", ".5f"])
    r.kv("sum of A_j", float(A.sum()), ".6f")
    write_csv(CSV + "parts.csv", ["t", "n"] + [f"p{j}" for j in range(1, 8)], rows)

    write_csv(CSV + "critical.csv", ["d", "T", "prompt", "above"], critical_rows())
    write_csv(CSV + "sourcestep.csv", ["t", "m05", "m01"], source_rows())
    rho2, rows = mode_rows()
    write_csv(CSV + "mode.csv", ["t", "a"], rows)

    r.line()
    r.line("Euler steps, +0.5 $, precursors frozen (exact level 2)")
    g = 0.5 * beta_eff() / hrr().Lam
    r.kv("decay rate of the distance to 2", g, ".2f", "1/s")
    r.kv("explicit step stable below 2/rate", 2e3 / g, ".2f", "ms")
    rr = []
    for h in (0.010, 0.020, 0.030):
        rr.append((h * 1e3, "explicit", 1.0 - g * h, *frozen(h, 4)[1:]))
        rr.append((h * 1e3, "implicit", 1.0 / (1.0 + g * h), *frozen(h, 4, True)[1:]))
    r.table(["h ms", "step", "factor", "n1", "n2", "n3", "n4"], rr,
            [".0f", "s", ".4f", ".4f", ".4f", ".4f", ".4f"])
    ex = [(x, 2.0 - math.exp(-g * x * 1e-3)) for x in np.linspace(0, 120, 121)]
    write_csv(CSV + "euler-exact.csv", ["t", "n"], ex)
    for nm, h, im in (("ex10", .010, False), ("ex30", .030, False), ("im30", .030, True)):
        m = int(round(0.120 / h))
        write_csv(CSV + f"euler-{nm}.csv", ["t", "n"],
                  [(i * h * 1e3, v) for i, v in enumerate(frozen(h, m, im))])
    write_csv(CSV + "inhour-branches.csv", ["u", "d"], inhour_rows())
    w = model.inhour_roots(0.5 * beta_eff(), hrr())
    write_csv(CSV + "inhour-dots.csv", ["u", "d"], [(slog(x), 0.5) for x in w])
    r.line()
    r.line("Axis of the inhour figure: symmetric logarithm u of omega")
    r.table(["omega 1/s", "u"], [(x, slog(x)) for x in
                                 (*w, -100.0, -10.0, -1.0, -0.1, -0.01, 0.01, 0.1, 1.0, 10.0,
                                  *(-hrr().l))], [".4g", ".3f"])
    extra(r)
    r.save(OUT)


if __name__ == "__main__":
    main()
