"""What one curie of Mo-99 costs in fissions: every hidden word multiplies the count.

atoms only -> one curie at the end of irradiation (EOB) -> one curie at the end
of processing (EOP) -> one six-day curie.  Teaching case: 5 d, 12 h (tag c).
"""
from __future__ import annotations

import math

import common as c
from common import model
from homayoun.report import Report


# [start: solve]
def survival(t_d: float) -> float:
    """Share of the atoms made during t_d days that is still there at the end."""
    x = c.LAM_MO * t_d * 86400.0
    return (1.0 - math.exp(-x)) / x


def floor() -> float:
    """Fissions per six-day curie for T -> 0 and d -> 0: the least any schedule needs."""
    return c.CI / c.LAM_MO / c.Y_MO / model.decay_factor(144.0, c.T_MO_H)


def solve(t_d: float = c.T_IRR_D, delay_h: float = c.DELAY_H):
    atoms = c.CI / c.LAM_MO                       # Mo-99 atoms in one curie
    bare = atoms / c.Y_MO                         # fissions, no decay at all
    eob = bare / survival(t_d)                    # one curie at EOB
    eop = eob / model.decay_factor(delay_h, c.T_MO_H)
    six = eop / model.decay_factor(144.0, c.T_MO_H)
    return dict(atoms=atoms, bare=bare, eob=eob, eop=eop, six=six,
                surv=survival(t_d), w12=model.decay_factor(delay_h, c.T_MO_H),
                f6=model.decay_factor(144.0, c.T_MO_H))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Fissions behind one curie of Mo-99 (5 d irradiation, 12 h to EOP)")
    r.kv("Mo-99 atoms in 1 Ci", s["atoms"], ".4e")
    r.kv("ng of Mo-99 in 1 Ci", s["atoms"] * c.molar("Mo-99") / model.avogadro() * 1e9, ".1f", "ng")
    r.kv("survival during 5 d", s["surv"], ".4f")
    for k, lab in (("bare", "fissions, no decay"), ("eob", "fissions, 1 Ci at EOB"),
                   ("eop", "fissions, 1 Ci at EOP"), ("six", "fissions, 1 six-day Ci")):
        r.kv(lab, s[k], ".4e")
        r.kv("   relative to the first", s[k] / s["bare"], ".3f")
    r.kv("energy of 1 six-day Ci", s["six"] / c.FPJ / 1e6, ".2f", "MJ")
    r.line()
    for t in (3.0, 5.0, 7.0, 14.0):
        r.line(f"T {t:2.0f} d: survival {survival(t):.4f}, per six-day Ci "
               f"{solve(t)['six']:.4e} (12 h), {solve(t, 0.0)['six']:.4e} (0 h)")
    r.line()
    r.line("How far is 1.88e18 from the least possible, and from a slower schedule?")
    base = s["six"]
    for lab, v in (("T -> 0, d = 0 (floor)", floor()), ("T = 3 d, d = 0", solve(3.0, 0.0)["six"]),
                   ("T = 5 d, d = 0", solve(5.0, 0.0)["six"]), ("T = 5 d, d = 12 h", base),
                   ("T = 5 d, d = 48 h", solve(5.0, 48.0)["six"]),
                   ("T = 5 d, d = 48 h, eta = 0.8", solve(5.0, 48.0)["six"] / 0.8)):
        r.kv(lab, v, ".4e")
        r.kv("   against 5 d, 12 h", v / base, ".3f")
    r.line()
    r.line("The same walk forward, for 1000 fissions")
    n = 1000.0 * c.Y_MO
    r.kv("atoms made", n, ".2f")
    r.kv("left at the end of irradiation", n * s["surv"], ".2f")
    r.kv("left at the end of processing", n * s["surv"] * s["w12"], ".2f")
    r.kv("left six days later", n * s["surv"] * s["w12"] * s["f6"], ".3f")
    r.kv("atoms in 1 Ci / (last / 1000)", s["atoms"] / (n * s["surv"] * s["w12"] * s["f6"] / 1000.0), ".4e")
    r.save("companion/ch27/expected/l_ladder.txt")


if __name__ == "__main__":
    main()
