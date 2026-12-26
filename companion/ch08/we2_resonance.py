"""WE 8-2 (A): resonance escape probability of an illustrative homogeneous
mixture (the HRR-like LEU cell smeared, A-140).

U-238 resonances below 1 keV (ENDF/B-VIII.0 via Ch 6), SLBW with Doppler
broadening at 293.6 K. p = exp(-N8 I_eff / (xi Sigma_s)) with I_eff from
the NR and WR approximations, and p from the ultra-fine numerical solution
(only U-238 capture, 2 keV -> 0.625 eV) for comparison. The infinite-
dilution integral shows what neglecting self-shielding would give.
"""
from __future__ import annotations

import math

import numpy as np

from common import (MASS_RATIO, data, dilution_u238, mixture, model, nxv, u238_resonances,
                    xs_func)
from homayoun.report import Report

E_TOP = 2000.0


def xi_sigma_s(mix, sp8, E=1.0):
    return (model.xi(MASS_RATIO["H-1"]) * mix["H-1"] * float(xs_func("H-1")(E))
            + model.xi(MASS_RATIO["O-16"]) * mix["O-16"] * float(xs_func("O-16")(E))
            + model.xi(MASS_RATIO["Al-27"]) * mix["Al-27"] * nxv("Al-27", "sigma_s_free")
            + model.xi(MASS_RATIO["U-238"]) * mix["U-238"] * sp8) * model.BARN


# [start: solve]
def solve(T=None, dilute=1.0):
    """dilute multiplies H, O and Al: less moderator per U-238 atom gives the
    dilution cross section of the fuel plates without changing anything else."""
    if T is None:
        T = float(data.reg("slowing08.temperature_K"))
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    mix = mixture()
    mix.update({n: dilute * mix[n] for n in ("H-1", "O-16", "Al-27")})
    res, awr, R = u238_resonances()
    sp8 = 4.0 * math.pi * (R * 0.1) ** 2
    N8 = mix["U-238"]
    s_d = dilution_u238(mix, 1.0)
    xs = xi_sigma_s(mix, sp8)
    # NR / WR quadrature
    E = np.logspace(math.log10(Ec), math.log10(1000.0), 200000)
    cap, el, sp = model.slbw(E, res, awr, R, T)
    I = {"inf": float(np.trapezoid(cap, np.log(E))),
         "NR": model.ri_numeric(E, cap, el, sp, s_d, "NR"),
         "WR": model.ri_numeric(E, cap, el, sp, s_d, "WR")}
    p = {k: model.escape_probability(N8, v, xs) for k, v in I.items()}
    # ultra-fine numerical solution
    du = float(data.reg("slowing08.mesh_du_fine"))
    u = model.make_mesh(E_TOP, Ec, [(Ec, du)])
    Em = E_TOP * np.exp(-0.5 * (u[:-1] + u[1:]))
    capm, elm, _ = model.slbw(Em, res, awr, R, T)
    sc = [(MASS_RATIO["H-1"], mix["H-1"] * model.BARN * xs_func("H-1")(Em)),
          (MASS_RATIO["O-16"], mix["O-16"] * model.BARN * xs_func("O-16")(Em)),
          (MASS_RATIO["Al-27"], np.full(len(Em), mix["Al-27"] * model.BARN
                         * nxv("Al-27", "sigma_s_free"))),
          (MASS_RATIO["U-238"], N8 * model.BARN * elm)]
    src = np.zeros(len(Em))
    src[0] = 1.0
    phi, q, _ = model.slowing_down(u, sc, N8 * model.BARN * capm, src)
    k1 = int(np.searchsorted(-Em, -1000.0))
    p["numeric"] = float(q[-1] / q[k1])
    I["numeric"] = -math.log(p["numeric"]) * xs / (N8 * model.BARN)
    return dict(T=T, N8=N8, s_d=s_d, sp8=sp8, xs=xs, I=I, p=p,
                ratio=mix["H-1"] / N8)
# [end: solve]


def main():
    d = solve()
    r = Report()
    mix = mixture()
    r.line("HRR-like homogeneous mixture (one standard element per cell)")
    r.kv("cell volume 7.7 x 8.1 x 60 cm", mix["V"], ".1f", "cm3")
    r.kv("water and Al volume fractions", f"{mix['fw']:.2f}, {mix['fa']:.2f}")
    rows = []
    for n, sig in (("H-1", float(xs_func("H-1")(1.0))), ("O-16", float(xs_func("O-16")(1.0))),
                   ("Al-27", nxv("Al-27", "sigma_s_free")), ("U-235", None),
                   ("U-238", d["sp8"])):
        rows.append([n, mix[n], sig if sig is not None else 0.0,
                     mix[n] * (sig or 0.0) * model.BARN])
    r.table(["nuclide", "N (1/cm3)", "sigma_s 1 eV (b)", "Sigma_s (1/cm)"], rows,
            ["s", ".4e", ".3f", ".5f"])
    r.line()
    r.kv("N(U-238)", d["N8"], ".4e", "1/cm3")
    r.kv("N(H)/N(U-238)", d["ratio"], ".1f")
    r.kv("dilution sigma_d per U-238 atom", d["s_d"], ".1f", "b")
    r.kv("potential scattering of U-238", d["sp8"], ".3f", "b")
    r.kv("xi*Sigma_s of the mixture (1 eV)", d["xs"], ".4f", "1/cm")
    r.line()
    r.line(f"U-238 resonances below 1 keV, {d['T']:g} K")
    r.table(["method", "I_eff (b)", "p"],
            [[k, d["I"][k], d["p"][k]] for k in ("inf", "NR", "WR", "numeric")],
            ["s", ".2f", ".5f"])
    r.kv("NR error in 1-p vs numeric", (1 - d["p"]["NR"]) / (1 - d["p"]["numeric"]) - 1, "+.3f")
    r.kv("WR error in 1-p vs numeric", (1 - d["p"]["WR"]) / (1 - d["p"]["numeric"]) - 1, "+.3f")
    r.save("companion/ch08/expected/we2_resonance.txt")


if __name__ == "__main__":
    main()
