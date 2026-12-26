"""WE 3-10 (A): can the semi-empirical mass formula replace the mass table
for production work? Decay energies along the A = 64 chain from the SEMF
(Krane constants) and from AME2020, with the pairing gap of odd-odd
nuclides.

Output: expected/we10_semf64.txt
"""
from __future__ import annotations

import common
from common import model, Report

SEMF = model.semf_from_register()
A = 64


# [start: solve]
def delta_semf(z: int, a: int) -> float:
    """Atomic mass excess (MeV) predicted by the SEMF."""
    return (z * model.delta("H-1") + (a - z) * model.delta("n")
            - SEMF.b(z, a))


def q_to_next(z: int, a: int, use_semf: bool) -> float:
    """Q (MeV) of the single-beta step Z -> Z+1 (beta-) on the chain;
    a negative value means the step Z+1 -> Z (EC) is the open one."""
    f = delta_semf if use_semf else (
        lambda zz, aa: model.delta(model.name_of(zz, aa)))
    return f(z, a) - f(z + 1, a)
# [end: solve]


def main() -> None:
    r = Report()
    r.line(f"Single-beta steps on the A = {A} chain (MeV)")
    r.line("Q(Z->Z+1) > 0: beta- possible; < 0: EC of Z+1 possible")
    r.line()
    rows = []
    for z in range(26, 32):
        qa, qs = q_to_next(z, A, False), q_to_next(z, A, True)
        rows.append([f"{model.name_of(z, A)} -> {model.name_of(z + 1, A)}",
                     qa, qs, qs - qa])
    r.table(["step", "AME2020", "SEMF", "SEMF-AME"], rows,
            ["s", "+.3f", "+.3f", "+.3f"])
    r.line()
    pair = SEMF.ap * A ** -0.75
    r.kv("pairing term ap A^(-3/4)", pair, ".3f", "MeV")
    r.kv("odd-odd above even-even (2 x pairing)", 2 * pair, ".3f", "MeV")
    r.kv("Zmin of the chain (SEMF Z_min formula)", SEMF.z_min(A), ".2f")
    d = [abs(x[3]) for x in rows]
    r.kv("mean |SEMF - AME| of the steps", sum(d) / len(d), ".3f", "MeV")
    cu = rows[3]
    r.kv("Cu-64 beta- Q, AME vs SEMF", f"{cu[1]:.3f} vs {cu[2]:.3f} MeV")
    ec = -rows[2][1], -rows[2][2]
    r.kv("Cu-64 EC Q, AME vs SEMF", f"{ec[0]:.3f} vs {ec[1]:.3f} MeV")
    r.save("companion/ch03/expected/we10_semf64.txt")


if __name__ == "__main__":
    main()
