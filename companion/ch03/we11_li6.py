"""WE 3-11 (A): the historical reactor route to F-18 (history only):
Li-6(n,a)t followed by O-16(t,n)F-18. Energy of the triton from a
thermal-neutron capture, the Coulomb barrier it meets on O-16, and the
WKB penetration as it slows down. No target or yield design.

Output: expected/we11_li6.txt
"""
from __future__ import annotations

import common
from common import data, model, Report, R

STEP1 = R("Li-6", "n", ["a"], "H-3")
STEP2 = R("O-16", "t", ["n"], "F-18")
R0 = data.reg("nuclear_models.r0_charge_fm")


# [start: solve]
def two_body_split(q: float, m1: float, m2: float) -> tuple[float, float]:
    """Kinetic energies of two products from a reaction at rest
    (thermal neutron, non-relativistic): T1 = Q m2/(m1+m2)."""
    return q * m2 / (m1 + m2), q * m1 / (m1 + m2)


def triton_on_o16(t_lab: float) -> tuple[float, float, float]:
    """(CM energy, barrier V_C, WKB penetration) for t + O-16."""
    m_t, m_o = model.mass_mev("t"), model.mass_mev("O-16")
    t_cm = model.e_cm(t_lab, m_t, m_o)
    v = model.coulomb_barrier(1, 3, 8, 16, R0)
    mu = m_t * m_o / (m_t + m_o)
    return t_cm, v, model.wkb_penetration(1, 8, t_cm, mu, v)
# [end: solve]


def main() -> None:
    q1, q2 = STEP1.q(), STEP2.q()
    t_t, t_a = two_body_split(q1, model.mass_mev("t"),
                              model.mass_mev("a"))
    r = Report()
    r.kv("Q of Li-6(n,a)t", q1, ".4f", "MeV")
    r.kv("triton energy (thermal neutron)", t_t, ".4f", "MeV")
    r.kv("alpha energy", t_a, ".4f", "MeV")
    r.kv("Q of O-16(t,n)F-18", q2, ".4f", "MeV")
    r.kv("natural abundance of Li-6 (NIST rep.)", data.abundance("Li-6"),
         ".4f")
    r.kv("natural abundance of O-16 (NIST rep.)", data.abundance("O-16"),
         ".5f")
    r.line()
    r.line("t + O-16 while the triton slows down (r0 = 1.2 fm)")
    rows = []
    for t in (round(t_t, 2), 2.0, 1.5, 1.0, 0.5):
        cm, v, p = triton_on_o16(t)
        rows.append([t, cm, v, cm / v, p])
    r.table(["T_t lab MeV", "E_cm", "V_C cm", "E/V_C", "WKB"], rows,
            [".2f", ".3f", ".3f", ".3f", ".2e"])
    r.save("companion/ch03/expected/we11_li6.txt")


if __name__ == "__main__":
    main()
