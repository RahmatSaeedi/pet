"""WE 4-10 (A/N): theranostic chains as a preview of Chapter 25.

Indirect routes make the therapeutic nuclide through a short-lived
precursor: Yb-176(n,g)Yb-177 -> Lu-177 and Te-130(n,g)Te-131(m) -> I-131.
The production rate is normalised to one atom per hour of the precursor
(Chapter 25 computes real rates); irradiation time is a teaching value.
The question: what happens after the end of bombardment (EOB)? The daughter
keeps growing (no equilibrium: the parent is the shorter-lived member).
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv


def lam_h(name):
    return inputs.lam_of(name, "h")


# [start: solve]
def chain_after_eob(lams, links, feed, t_irr, t_after):
    """Atoms after EOB for a constant production into member `feed` during
    t_irr (augmented matrix: a source state), then free decay."""
    m = model.chain_matrix(lams, links)
    rates = np.zeros(len(lams))
    rates[feed] = 1.0
    a = model.with_source(m, rates)
    n_eob = model.solve_expm(a, np.r_[np.zeros(len(lams)), 1.0], t_irr)[:-1]
    return model.solve_expm(m, n_eob, t_after)


def peak_after_eob(lams, links, feed, member, t_irr, t_hi):
    ts = np.linspace(0.0, t_hi, 8001)
    n = chain_after_eob(lams, links, feed, t_irr, ts)
    act = lams[member] * n[member]
    k = int(np.argmax(act))
    # refine the grid maximum (bounded scalar search around it)
    from scipy.optimize import minimize_scalar
    h = ts[1] - ts[0]
    g = lambda t: -lams[member] * chain_after_eob(  # noqa: E731
        lams, links, feed, t_irr, float(t))[member]
    res = minimize_scalar(g, bounds=(max(0.0, ts[k] - h), ts[k] + h),
                          method="bounded", options={"xatol": 1e-6})
    return float(res.x), -res.fun / act[0], act


def solve():
    t_irr = data.reg("chains04.irradiation_h")
    out = {}
    # Yb-177 -> Lu-177
    ly = [lam_h("Yb-177"), lam_h("Lu-177")]
    out["Yb-177 -> Lu-177"] = peak_after_eob(ly, [(0, 1, 1.0)], 0, 1,
                                           t_irr, 72.0)
    # Te-131 (ground state fed) -> I-131
    lt = [lam_h("Te-131m"), lam_h("Te-131"), lam_h("I-131")]
    it = inputs.br("Te-131m", "IT")
    links = [(0, 1, it), (0, 2, 1.0 - it), (1, 2, 1.0)]
    out["Te-131 fed -> I-131"] = peak_after_eob(lt, links, 1, 2, t_irr, 72.0)
    out["Te-131m fed -> I-131"] = peak_after_eob(lt, links, 0, 2, t_irr, 480.0)
    # two-member closed form for the pure-precursor limits (WE check)
    tm_yb = model.t_max_daughter(ly[0], ly[1])
    tm_te = model.t_max_daughter(lt[1], lt[2])
    return t_irr, out, tm_yb, tm_te
# [end: solve]


def main():
    t_irr, out, tm_yb, tm_te = solve()
    r = Report()
    r.kv("irradiation time (teaching)", t_irr, ".0f", "h")
    r.kv("Te-131m IT fraction", inputs.br("Te-131m", "IT"), ".3f")
    r.line()
    r.table(["chain, production into", "t_max after EOB h",
             "A(max) / A(EOB)"],
            [[k, v[0], v[1]] for k, v in out.items()], ["s", ".2f", ".3f"])
    r.line()
    r.line("Closed-form t_max for a pure precursor at t = 0 (no daughter):")
    r.kv("Yb-177 -> Lu-177", tm_yb, ".2f", "h")
    r.kv("Te-131 -> I-131", tm_te, ".2f", "h")
    # the same target with the other evaluated half-life of Te-131m
    alt = float(data.nuc("Te-131m")["alt_nubase2020"]["value"])
    lt2 = [math.log(2) / alt, lam_h("Te-131"), lam_h("I-131")]
    it2 = inputs.br("Te-131m", "IT")
    t2, ratio2, _ = peak_after_eob(lt2, [(0, 1, it2), (0, 2, 1.0 - it2),
                                         (1, 2, 1.0)], 0, 2, t_irr, 480.0)
    r.line()
    r.kv("Te-131m half-life in NUBASE2020", alt, ".2f", "h")
    r.kv("  I-131 maximum after EOB, A(max)/A(EOB)",
         f"{t2:.1f} h, {ratio2:.2f}", width=44)
    r.save("companion/ch04/expected/we10_theranostic.txt")

    # each activity relative to its own value at the end of irradiation, over
    # a range long enough to contain the latest peak (90.6 h)
    ts = np.linspace(0.0, 168.0, 169)
    ly = [lam_h("Yb-177"), lam_h("Lu-177")]
    n = chain_after_eob(ly, [(0, 1, 1.0)], 0, t_irr, ts)
    a_lu, a_yb = ly[1] * n[1], ly[0] * n[0]
    lt = [lam_h("Te-131m"), lam_h("Te-131"), lam_h("I-131")]
    it = inputs.br("Te-131m", "IT")
    links = [(0, 1, it), (0, 2, 1.0 - it), (1, 2, 1.0)]
    n2 = chain_after_eob(lt, links, 1, t_irr, ts)
    a_i = lt[2] * n2[2]
    n3 = chain_after_eob(lt, links, 0, t_irr, ts)
    a_i3 = lt[2] * n3[2]
    write_csv("diagrams/data/ch04-theranostic.csv", ["t", "lu", "yb", "i", "im"],
              [[ts[k], a_lu[k] / a_lu[0], a_yb[k] / a_lu[0], a_i[k] / a_i[0],
                a_i3[k] / a_i3[0]] for k in range(len(ts))])


if __name__ == "__main__":
    main()
