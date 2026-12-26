"""Lesson i-mo99: Mo-98(n,g)Mo-99 in the trap and in the core, saturation,
carrier-added specific activity and the mass for a weekly demand.
Output: expected/l_i_mo99.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def mo_state(position: str, t_d: float, mass_g: float = 1.0) -> dict:
    """Mo-99 from natural Mo (constant target, no Mo-99 burn-out)."""
    r98 = c.r_ng("Mo-98", position)
    lam = m.lam("Mo-99")
    n98 = (mass_g * c.NA / m.element_weight("Mo")
           * data.abundance("Mo-98"))
    n99 = float(m.two_step(n98, r98, r98, lam, t_d * c.DAY))
    a_gbq = n99 * lam / 1e9
    sa = a_gbq / (mass_g * 1e3)                  # GBq per mg of element
    return dict(rate=r98, a=a_gbq, sa=sa,
                ratio=sa / c.sa_free_gbq_per_mg("Mo-99"))
# [end: solve]


def main():
    r = Report()
    lam = m.lam("Mo-99")
    r.kv("Mo-99 half-life", data.half_life("Mo-99", "h"), ".2f", "h")
    r.kv("Mo-98 atom fraction", data.abundance("Mo-98"), ".4f")
    for pos in ("trap", "core"):
        s = mo_state(pos, 7.0)
        r.line()
        r.line(f"position {pos}: 1 g natural Mo, 7 d")
        r.kv("  capture rate per Mo-98 atom", s["rate"], ".4e", "1/s")
        r.kv("  rate / lambda(Mo-99)", s["rate"] / lam, ".3e")
        r.kv("  Mo-99 activity at EOB", s["a"], ".4g", "GBq")
        r.kv("  specific activity", s["sa"], ".4g", "GBq/mg")
        r.kv("  SA / SA carrier-free", s["ratio"], ".3e")
    r.line()
    r.line("Trap, 1 g Mo: activity at EOB against irradiation time")
    rows = []
    for d in (1, 3, 7, 14, 28):
        s = mo_state("trap", d)
        rows.append([d, 1 - math.exp(-lam * d * c.DAY), s["a"]])
    r.table(["T d", "S(T)", "A GBq"], rows, [".0f", ".4f", ".4g"])
    r.line()
    keep = math.exp(-lam * 24 * c.HOUR)
    a1 = mo_state("trap", 7.0)["a"]
    need = 100.0 / (keep * a1)
    r.kv("kept in 24 h to delivery", keep, ".4f")
    r.kv("Mo mass for 100 GBq delivered (7 d)", need, ".3g", "g")
    r.save("companion/ch25/expected/l_i_mo99.txt")


if __name__ == "__main__":
    main()
