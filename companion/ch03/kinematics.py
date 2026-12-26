"""Lessons of section d (Q-values and thresholds): the three threshold
formulas side by side, the centre-of-mass share of the beam energy, and
the identities that tie (p,n) and (n,p) Q-values to beta-decay energies.

Outputs: expected/kinematics_threshold.txt, kinematics_cm.txt,
kinematics_identity.txt
"""
from __future__ import annotations

import common
from common import model, Report, R

CASES = [R("O-18", "p", ["n"], "F-18"), R("Ni-64", "p", ["n"], "Cu-64"),
         R("Y-89", "p", ["n"], "Zr-89"), R("Zn-68", "p", ["n"], "Ga-68"),
         R("Ni-64", "p", ["n", "n"], "Cu-63"),
         R("N-14", "p", ["a"], "C-11"), R("O-16", "p", ["a"], "N-13"),
         R("Ni-64", "d", ["n", "n"], "Cu-64"),
         R("Rb-85", "p", ["n"] * 4, "Sr-82")]


# [start: solve]
def three_thresholds(r: model.Reaction) -> tuple[float, ...]:
    """Q and the threshold by the three formulas (MeV)."""
    q = r.q()
    m_a, m_x = model.mass_mev(r.projectile), model.mass_mev(r.target)
    m_b = sum(model.mass_mev(e) for e in r.ejectiles)
    m_y = model.mass_mev(r.product)
    return (q, model.threshold_nonrel(q, m_a, m_x),
            model.threshold_krane(q, m_a, m_b, m_y),
            model.threshold_exact(q, m_a, m_x))
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Threshold energies by three formulas (MeV)")
    r.line("nonrel: -Q(1+ma/mX)   final-mass: -Q(mY+mb)/(mY+mb-ma)")
    r.line("exact:  -Q(1+ma/mX+|Q|/(2 mX c^2))")
    r.line()
    rows = []
    for c in CASES:
        q, t1, t2, t3 = three_thresholds(c)
        rows.append([c.label(), q, t1, t2, t3, (t3 - t1) * 1000])
    r.table(["reaction", "Q", "nonrel", "final-mass", "exact",
             "ex-nr keV"], rows,
            ["s", ".4f", ".4f", ".4f", ".4f", ".2f"])
    r.save("companion/ch03/expected/kinematics_threshold.txt")
    r = Report()
    r.line("Centre-of-mass share of the lab energy, m_X/(m_a+m_X)")
    rows = []
    for tgt, proj in [("O-18", "p"), ("Ni-64", "p"), ("Y-89", "p"),
                      ("Ni-64", "d"), ("O-16", "t"), ("Li-6", "n")]:
        m_a, m_x = model.mass_mev(proj), model.mass_mev(tgt)
        rows.append([f"{proj} + {tgt}", m_x / (m_a + m_x),
                     model.e_cm(10.0, m_a, m_x)])
    r.table(["system", "share", "E_cm at 10 MeV"], rows,
            ["s", ".4f", ".3f"])
    r.save("companion/ch03/expected/kinematics_cm.txt")
    r = Report()
    r.line("Identities (MeV): Q(p,n) = -Q_EC(product) - [D(n) - D(H-1)]")
    r.line("                  Q(n,p) = +[D(n) - D(H-1)] - Q_beta-(product)")
    dn = model.delta("n") - model.delta("H-1")
    r.kv("D(n) - D(H-1)", dn, ".6f", "MeV")
    rows = []
    for tgt, prod in [("O-18", "F-18"), ("Ni-64", "Cu-64"),
                      ("Y-89", "Zr-89"), ("Zn-68", "Ga-68")]:
        q = model.q_value([tgt, "p"], [prod, "n"])
        rows.append([f"{tgt}(p,n){prod}", q,
                     -model.q_ec(prod, tgt) - dn])
    for tgt, prod in [("Zn-64", "Cu-64"), ("Ni-58", "Co-58")]:
        q = model.q_value([tgt, "n"], [prod, "p"])
        rows.append([f"{tgt}(n,p){prod}", q,
                     dn - model.q_beta_minus(prod, tgt)])
    r.table(["reaction", "Q direct", "Q identity"], rows,
            ["s", ".6f", ".6f"])
    r.save("companion/ch03/expected/kinematics_identity.txt")


if __name__ == "__main__":
    main()
