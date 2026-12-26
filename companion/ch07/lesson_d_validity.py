"""Lesson d-validity: how far Fick's law (D = 1/(3 Sigma_t), isotropic
scattering, one speed) is from exact transport in an infinite medium, as a
function of the number of secondaries per collision c; the c of the
campus materials (Lamarsh Table II.3); and the time-scale condition."""
from __future__ import annotations

import common  # noqa: F401  (puts companion/ on sys.path)
import lib_d
from common import element, model, moderator
from homayoun.report import Report

C_VALUES = [0.3, 0.5, 0.8, 0.9, 0.95, 0.99, 1.01, 1.05, 1.1, 1.3, 1.5]


# [start: solve]
def solve():
    rows = []
    for c in C_VALUES:
        diff = 3.0 * abs(1.0 - c)                   # kappa^2 or B^2, Fick
        if c < 1.0:
            ex = lib_d.kappa_exact(c) ** 2
        else:
            ex = lib_d.buckling_exact(c) ** 2
        rows.append((c, diff, ex, lib_d.d_ratio(c)))
    mats = []
    for name in ("H2O", "Be", "C", "Al", "Cd"):
        e = element(name)
        st = e["N"] * (e["sigma_s"] + e["sigma_a"])
        mats.append((name, st, e["N"] * e["sigma_a"],
                     e["sigma_s"] / (e["sigma_s"] + e["sigma_a"]), 1 / st))
    return rows, mats
# [end: solve]


def main():
    rows, mats = solve()
    r = Report()
    r.line("Infinite one-speed medium, isotropic scattering (Sigma_t = 1):")
    r.line("relaxation kappa^2 (c < 1) or buckling B^2 (c > 1)")
    r.table(["c", "Fick 3|1-c|", "exact", "D_exact/D_Fick"],
            [list(x) for x in rows], [".2f", ".5f", ".5f", ".4f"])
    r.line()
    r.line("Scattering ratio c = Ss/St at 2200 m/s (Lamarsh Table II.3)")
    r.table(["medium", "St 1/cm", "Sa 1/cm", "c", "mfp cm"],
            [list(x) for x in mats], ["s", ".4f", ".4e", ".5f", ".4f"])
    w = moderator("H2O")
    vbar = 2.2e5 / model.maxwell_factor()         # mean Maxwellian speed
    r.line()
    r.kv("mean speed vbar = v0/0.886", vbar, ".3e", "cm/s")
    r.kv("1/(vbar Sigma_tr), water", 1.0 / (vbar / (3.0 * w["D_cm"])), ".2e",
         "s")
    r.save("companion/ch07/expected/lesson_d_validity.txt")


if __name__ == "__main__":
    main()
