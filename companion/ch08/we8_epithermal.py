"""WE 8-8 (A): the thermal-to-epithermal flux ratio f from slowing-down theory,
and the epithermal share of (n,gamma) rates in isotope targets.

Infinite homogeneous medium: below the source region the epithermal flux
per unit lethargy is q/(xi Sigma_s); all neutrons that reach thermal are
absorbed there, so q = phi_0 sum(N g sigma_0) with the conventional 2200 m/s
flux phi_0 (Westcott). Hence f = phi_0/phi_epi = xi Sigma_s / sum(N g sigma_0).
Target rate per atom: R = phi_0 g sigma_0 + phi_epi I_0 (Hogdahl, Ch 6), so
the epithermal share is I_0/(f g sigma_0 + I_0).
"""
from __future__ import annotations

from common import (MASS_RATIO, THERMAL_KEY, data, mixture, model, moderator, nxv,
                    u238_resonances, xs_func)
from homayoun.report import Report

MODS = ["H2O", "D2O", "Be", "graphite"]
TARGETS = ["Mo-98", "Co-59", "Lu-176"]


def f_moderator(name):
    comp = moderator(name)["nuclides"]
    xs = sum(model.xi(MASS_RATIO[n]) * N * float(xs_func(n)(1.0)) for n, N in comp)
    sa = sum(N * nxv(THERMAL_KEY[n], "sigma_g") * nxv(THERMAL_KEY[n], "g_g") for n, N in comp)
    return xs / sa


def f_mixture():
    mix = mixture()
    R = u238_resonances()[2] / 10.0
    xs = (model.xi(MASS_RATIO["H-1"]) * mix["H-1"] * float(xs_func("H-1")(1.0))
          + model.xi(MASS_RATIO["O-16"]) * mix["O-16"] * float(xs_func("O-16")(1.0))
          + model.xi(MASS_RATIO["Al-27"]) * mix["Al-27"] * nxv("Al-27", "sigma_s_free")
          + model.xi(MASS_RATIO["U-238"]) * mix["U-238"] * 4 * 3.141592653589793 * R * R)
    sa = (mix["H-1"] * nxv("H-1", "sigma_g") * nxv("H-1", "g_g")
          + mix["O-16"] * nxv("O-16", "sigma_g") * nxv("O-16", "g_g")
          + mix["Al-27"] * nxv("Al-27", "sigma_g") * nxv("Al-27", "g_g")
          + mix["U-238"] * nxv("U-238", "sigma_g") * nxv("U-238", "g_g")
          + mix["U-235"] * (nxv("U-235", "sigma_g") * nxv("U-235", "g_g")
                            + nxv("U-235", "sigma_f") * nxv("U-235", "g_f")))
    return xs / sa


# [start: solve]
def solve():
    media = [(m, f_moderator(m)) for m in MODS]
    media.append(("HRR mixture", f_mixture()))
    tg = []
    for t in TARGETS:
        s0, g, I0 = nxv(t, "sigma_g"), nxv(t, "g_g"), nxv(t, "I_g")
        share = [I0 / (f * g * s0 + I0) for _, f in media]
        tg.append((t, s0, g, I0, I0 / s0, share))
    return media, tg
# [end: solve]


def main():
    media, tg = solve()
    r = Report()
    comp = moderator("H2O")["nuclides"]
    r.line("water: Sigma_a0 = sum N g sigma_0 (2200 m/s, Westcott g)")
    for n, N in comp:
        r.kv(f"  {n}: N, g, sigma_0",
             f"{N:.4e}, {nxv(n, 'g_g'):.4f}, {nxv(n, 'sigma_g'):.5g} b")
    r.kv("  Sigma_a0 of water", sum(N * nxv(n, "g_g") * nxv(n, "sigma_g")
                                   for n, N in comp) * model.BARN, ".5f", "1/cm")
    r.line()
    r.line("f = phi_0/phi_epi in an infinite medium (xi Sigma_s at 1 eV)")
    r.table(["medium", "f"], [[m, f] for m, f in media], ["s", ".1f"])
    r.line()
    r.line("Target data (Ch 6): sigma_0 (b), Westcott g, I_0 above 0.5 eV (b)")
    r.table(["target", "sigma_0", "g", "I_0", "Q0=I0/s0"],
            [[t, s, g, i, q] for t, s, g, i, q, _ in tg], ["s", ".4g", ".3f", ".4g", ".3g"])
    r.line()
    r.line("Epithermal share of the capture rate in each medium")
    r.table(["target"] + [m[:8] for m, _ in media],
            [[t] + sh for t, *_, sh in tg], ["s"] + [".3f"] * len(media))
    r.save("companion/ch08/expected/we8_epithermal.txt")
    # teaching positions of Ch 6 (f values are Ch 6 teaching values, tag c)
    pos = data.reg("spectra06.positions")
    fpos = [float(x) for x in data.reg("spectra06.f_ratio")]
    r = Report()
    r.line("Teaching positions of Chapter 6: f and the epithermal share")
    rows = [[p[:18], f] + [I0 / (f * g * s0 + I0) for _, s0, g, I0, _, _ in tg]
            for p, f in zip(pos, fpos)]
    r.table(["position", "f"] + [t for t, *_ in tg], rows,
            ["s", ".3g"] + [".3f"] * len(tg))
    r.line()
    r.line("f at which the epithermal share is one half: f = Q0/g")
    r.table(["target", "Q0/g"], [[t, i / s / g] for t, s, g, i, _, _ in tg], ["s", ".1f"])
    r.save("companion/ch08/expected/we8_positions.txt")


if __name__ == "__main__":
    main()
