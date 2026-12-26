"""Lesson 13-c-spectrum: how much of the water-temperature coefficient is
thermal leakage?

Model: thermal non-leakage P_TNL = 1/(1 + L2^2 B^2) with the EIR fresh-LEU
two-group constants (L2^2 = D2/Sa2) and the ANL buckling (Ch 10 overlay).
If the thermal diffusion area grows as T^m with the absolute water
temperature (m = 1/2 for 1/v absorption with constant D; m = 1 if D also
grows as sqrt T), d ln P_TNL/dT = -m (L2^2 B^2/(1 + L2^2 B^2))/T.
The rest of the ANL 38-50 C slope is the spectral (eta, f) part.
"""
from __future__ import annotations

from common import data
from homayoun.report import Report


# [start: solve]
def solve(T_C: float = 44.0):
    row = data.reg("hrr_xs2g.fuel_leu_bu0")
    D2, Sa2 = float(row[1]), float(row[3])
    L22 = D2 / Sa2                                    # cm2
    B2 = float(data.reg("hrr.anl_buckling_cm2"))      # 1/cm2
    x = L22 * B2
    T = T_C + 273.15
    anl = float(data.reg("hrr.alpha_water_temperature"))
    out = []
    for m in (0.5, 1.0):
        leak = -m * x / (1.0 + x) / T                 # d ln k / dT, 1/K
        out.append((m, leak, anl - leak, leak / anl))
    return L22, B2, x, T, anl, out
# [end: solve]


def main():
    L22, B2, x, T, anl, out = solve()
    rep = Report()
    rep.line("Thermal-leakage part of the water-temperature coefficient")
    rep.kv("L2^2 = D2/Sa2 (EIR, fresh LEU)", L22, ".4f", "cm2")
    rep.kv("ANL buckling B^2", B2, ".4e", "1/cm2")
    rep.kv("L2^2 B^2", x, ".5f")
    rep.kv("thermal non-leakage P_TNL", 1 / (1 + x), ".5f")
    rep.kv("mean water temperature", T, ".2f", "K")
    rep.kv("ANL slope 38-50 C (const. density)", anl * 1e5, ".3f", "pcm/C")
    rep.line()
    rep.table(["m in L2^2 ~ T^m", "leakage pcm/C", "rest pcm/C",
               "leakage share"],
              [[m, a * 1e5, b * 1e5, c] for m, a, b, c in out],
              [".1f", ".3f", ".3f", ".3f"])
    rep.save("companion/ch13/expected/l_spectrum.txt")


if __name__ == "__main__":
    main()
