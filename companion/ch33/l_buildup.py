"""Lessons 3-5: buildup from the book's Monte Carlo, the G-P fit, the
independent check against Berger's published concrete fit, and layers."""
import numpy as np

import common as C
import wall_runs as W
from common import m

FIT_CASES = [("water", 0.5), ("water", 1.0), ("water", 2.0), ("concrete", 0.5),
             ("concrete", 1.0), ("concrete", 2.0), ("iron", 1.0), ("lead", 1.0),
             ("lead", 2.0)]
SHOW_CASES = FIT_CASES[:7] + [("lead", 0.5)] + FIT_CASES[7:]   # lead 0.5 MeV: the F-18 examples
X_FIT = np.array([0.5, 1, 2, 3, 4, 5, 7, 10])
X_SHOW = [1, 2, 4, 7, 10]


# [start: solve]
def fit_all():
    """G-P parameters (b, c, a, Xk, d) fitted to the MC points at X_FIT."""
    out = {}
    for med, E in FIT_CASES:
        case = C.load_case(med, E)
        B = C.b_at(case, X_FIT)
        par, err = m.gp_fit(X_FIT, B)
        out[(med, E)] = (par, err)
    return out
# [end: solve]


def berger_check():
    rows = []
    case = C.load_case("concrete", 1.0)
    C0, D0, _ = m.BERGER_CONCRETE_KERMA[1.0]
    for x in X_SHOW:
        mc, ber = float(C.b_at(case, x)), float(m.berger(x, C0, D0))
        rows.append((x, mc, ber, mc / ber - 1.0))
    return rows


def other_energies():
    """Ours against NUREG/CR-5740 at 0.5 and 2 MeV: (case, differences at X_SHOW)."""
    pub = m.xs_data()["nureg5740"]["exposure_buildup"]
    nbs = W.load()["nbs"]["NBS concrete, 0.5 MeV"]
    out = []
    for med, E in (("water", 0.5), ("water", 2.0), ("lead", 0.5), ("lead", 2.0), ("concrete", 0.5), ("concrete", 2.0)):
        case = C.load_case(med, E)
        p = [pub[med][E][pub["mfp"].index(x)] for x in X_SHOW]
        out.append((f"{med} {E:g}", [float(C.b_at(case, x)) / q - 1 for x, q in zip(X_SHOW, p)]))
        if (med, E) == ("concrete", 0.5):
            out.append(("concrete of the report 0.5", [nbs[f"B{x}"] / q - 1 for x, q in zip(X_SHOW, p)]))
    return out


def main():
    r = C.Report()
    r.line("Buildup B (air kerma), isotropic point source, infinite medium")
    r.table(["case"] + [f"{x} mfp" for x in X_SHOW],
            [[f"{me} {E:g} MeV"] + [float(C.b_at(C.load_case(me, E), x)) for x in X_SHOW]
             for me, E in SHOW_CASES], ["s"] + [".3f"] * len(X_SHOW))
    r.line()
    r.line("Concrete 1 MeV: this MC vs Berger fit (tissue kerma, ORNL-RSIC-26)")
    r.table(["mfp", "MC", "Berger", "MC/Berger-1"], [list(x) for x in berger_check()],
            [".0f", ".3f", ".3f", "+.1%"])
    r.line()
    r.line("Ours / NUREG/CR-5740 - 1 at 0.5 and 2 MeV")
    r.table(["case"] + [f"{x} mfp" for x in X_SHOW], [[a] + b for a, b in other_energies()],
            ["s"] + ["+.1%"] * len(X_SHOW))
    r.line()
    r.line("Geometric-progression fit (0.5 to 10 mfp): b c a Xk d, max error")
    rows = []
    for (me, E), (p, err) in fit_all().items():
        rows.append([f"{me} {E:g}"] + list(p) + [err])
    r.table(["case", "b", "c", "a", "Xk", "d", "max err"], rows,
            ["s", ".3f", ".3f", ".4f", ".2f", ".4f", ".1%"])
    r.save("companion/ch33/expected/l_buildup.txt")


if __name__ == "__main__":
    main()
