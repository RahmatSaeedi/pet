"""Lessons 8-13: competing channels, window rule, purity, and the three
products of solid targets. Worked examples 2 and 5."""
from __future__ import annotations

import c29 as c
import setup29 as s
import t29chan as ch
from setup29 import Report, m

W = s.windows()


def case(el: str, w=None, i=None, t_irr=None, wait=None, basis="best",
         theta=None) -> dict:
    """Everything about one band: rates, activities, purities."""
    w = w or W[el]
    th = theta or s.THETA[el]
    p = s.PROD[el]
    i = s.I_SOLID if i is None else i
    t_irr = s.IRR_H[el] if t_irr is None else t_irr
    wait = s.WAIT_H[el] if wait is None else wait
    r = ch.rates(el, th, *w, basis)
    a0 = ch.activities(r, i, t_irr, 0.0)
    a = ch.activities(r, i, t_irr, wait)
    return {"w": w, "Y": r[p], "rates": r, "a0": a0, "a": a,
            "EOB": a0[p] / 1e9, "el": ch.element_purity(a, p),
            "all": ch.all_purity(a, p), "el0": ch.element_purity(a0, p),
            "R": {k: v / a[p] for k, v in a.items() if k != p},
            "R0": {k: v / a0[p] for k, v in a0.items() if k != p}}


def print_case(r: Report, el: str, x: dict) -> None:
    p = s.PROD[el]
    r.line(f"{el} {x['w'][0]:g}->{x['w'][1]:g} MeV: Y {x['Y']:.4e} "
           f"EOB {x['EOB']:.3f} GBq")
    r.line(f"   element purity {x['el']:.5f} (EOB {x['el0']:.5f}), all "
           f"{x['all']:.5f}")
    for k, v in x["rates"].items():
        if k != p:
            r.line(f"   {k:6s} atoms/{p} {v / x['Y']:.3e}  activity ratio "
                   f"EOB {x['R0'].get(k, 0):.3e} later {x['R'].get(k, 0):.3e}")


def ratio(el: str, e: float, basis="best") -> float:
    d = c.CH[el]
    a = m.sigma_at(e, d["p2n"][0], d["p2n"][1], basis)
    return a / m.sigma_at(e, d["main"][0], d["main"][1], basis)


def channels() -> None:
    r = Report().line("sigma (mb) and ratio (p,2n)/(p,n)")
    for el in ("Ni", "Zn", "Y"):
        d = c.CH[el]
        r.line(f"{el}: threshold (p,n) {m.threshold(*d['main'][:2]):.3f}, "
               f"(p,2n) {m.threshold(*d['p2n'][:2]):.3f} MeV")
        r.table(["E", "(p,n)", "(p,2n)", "ratio"],
                [[e, m.sigma_at(e, *d["main"][:2]),
                  m.sigma_at(e, *d["p2n"][:2]), ratio(el, e)]
                 for e in (8, 9, 10, 11, 12, 12.5, 13, 13.5, 14, 15, 16)],
                ["g", ".1f", ".1f", ".4f"])
    r.save("companion/ch29/expected/l_channels.txt")


def window_table() -> None:
    r = Report().line("Window rule on two data bases, unrounded")
    for b in ("best", "tendl"):
        w = s.windows(b, rnd=2)
        r.line(f"{b}: " + "  ".join(f"{k} {v[0]:.2f}->{v[1]:.2f}"
                                    for k, v in w.items()))
    for el in W:
        ei, eo = W[el]
        k = c.CH[el]["main"]
        full = m.yield_integral(k[0], el, m.threshold(*k[:2]), ei, k[1])
        for f in (0.7, 0.8, 0.9, 1.0):
            e = m.e_out_rule(k[0], el, k[1], ei, f) if f < 1 else \
                m.threshold(*k[:2])
            y = m.yield_integral(k[0], el, e, ei, k[1]) / full
            r.line(f"{el} from {ei:g}: keep {f:.2f} -> E_out {e:.2f}, share "
                   f"{y:.3f}, mg/cm2 {m.rho_t(ei, e, el) * 1e3:.1f}")
    r.save("companion/ch29/expected/l_window.txt")


def ga_study() -> dict:
    """Ga-68: purity 0, 1, 3 and 5 h after EOB against E_in, with the exit
    energy of the rule; and with thickness and enrichment changed alone."""
    out = {}
    for ei in (10, 11, 11.5, 12, 12.5, 13.1, 13.5, 14, 15):
        eo = m.e_out_rule("Zn-68(p,n)Ga-68", "Zn", c.ZN["main"][1], ei, 0.8)
        x = {t: case("Zn", (ei, eo), wait=t) for t in (0, 1, 3, 5)}
        out[ei] = {"eo": eo, "Y": x[0]["Y"], "EOB": x[0]["EOB"],
                   "el": {t: x[t]["el"] for t in x},
                   "R66": x[3]["R"]["Ga-66"], "R67": x[3]["R"]["Ga-67"]}
    return out


def we2() -> dict:
    x = case("Y")
    y3 = case("Y", (14.0, 9.0))
    t = case("Y", basis="tendl")
    r = Report()
    print_case(r, "Y", x)
    r.line("band of Chapters 3 and 28")
    print_case(r, "Y", y3)
    r.line("same band, both channels TENDL")
    print_case(r, "Y", t)
    for d in (0, 1, 3, 7, 14):
        z = case("Y", wait=24.0 * d)
        r.line(f"   after {d:2d} d: Zr-88/Zr-89 {z['R']['Zr-88']:.3e}  Zr-89 "
               f"{z['a']['Zr-89'] / 1e9:.3f} GBq")
    r.save("companion/ch29/expected/we2.txt")
    return x


def we5() -> dict:
    r = Report()
    x = case("Zn")
    print_case(r, "Zn", x)
    print_case(r, "Zn", case("Zn", (14.0, 9.0)))
    g = ga_study()
    for ei, v in g.items():
        r.line(f"{ei:5g}->{v['eo']:.2f} EOB {v['EOB']:5.1f} "
               + " ".join(f"{t}h {p:.4f}" for t, p in v["el"].items())
               + f" {v['R66']:.1e} {v['R67']:.1e}")
    for t in (0.5, 1.0, 2.0):
        z = case("Zn", t_irr=t)
        r.line(f"irradiation {t:g} h: EOB {z['EOB']:.1f} el {z['el']:.5f}")
    th = dict(s.THETA["Zn"])
    r.line("isotopic mix " + " ".join(f"{k} {v:.4f}" for k, v in th.items()))
    z = case("Zn", theta={"Zn-68": 1.0})
    r.line(f"pure Zn-68: el {z['el']:.5f} R67 {z['R']['Ga-67']:.3e}")
    r.save("companion/ch29/expected/we5.txt")
    return x


def cu64() -> None:
    r = Report()
    for w in ((12.0, 9.0), W["Ni"]):
        for b in ("best", "tendl"):
            r.line("basis " + b)
            print_case(r, "Ni", case("Ni", w, basis=b))
    for t in (0, 4, 12, 24, 48):
        z = case("Ni", wait=t)
        r.line(f"wait {t:2d} h: el {z['el']:.5f} all {z['all']:.5f} Cu-64 "
               f"{z['a']['Cu-64'] / 1e9:.2f} GBq, Co-55 {z['R']['Co-55']:.2e}")
    r.save("companion/ch29/expected/l_cu64.txt")


if __name__ == "__main__":
    channels()
    window_table()
    cu64()
    we2()
    we5()
