"""WE 13-8 (N): stability map with hypothetical positive coefficients.

The HRR benchmark coefficients are all negative. For teaching (A-245):
(A) the coolant coefficient (water temperature + density) is replaced by a
    positive value chi_c, the Doppler coefficient kept: the power coefficient
    (static test) and the largest real part of the eigenvalues of the
    linearised two-node model (dynamic test);
(B) the fuel coefficient is replaced by a positive value chi_f, the negative
    coolant coefficient kept: the net power coefficient stays negative,
    and the power at which a complex pair crosses into the right half plane
    is found by bisection (oscillatory instability). Powers far above
    nominal only turn up the loop gain; they describe no reactor.
"""
from __future__ import annotations

import numpy as np

from common import data, feedback, kin, model, thermal
from homayoun.report import Report, write_csv


def growth(k, th, fb, P0):
    ev = model.poles(k, th, fb, P0)
    i = int(np.argmax(ev.real))
    return float(ev[i].real), float(abs(ev[i].imag))


# [start: solve]
def solve():
    k, th, fb0 = kin(), thermal(), feedback()
    cases = data.reg("ch13.stability_cases")
    dTf, dTc = (T - th.Tin for T in model.steady_temps(1.0e6, th))  # K/MW
    chi_c0, chi_f0 = -fb0.af * dTf / dTc, -fb0.ac * dTc / dTf     # 1/K
    part_a = []
    for chi_c in cases["hyp_coolant_coeff_pcm_per_C"]:
        fb = model.Feedback(fb0.af, chi_c * 1e-5)
        row = [chi_c, (fb.af * dTf + fb.ac * dTc) * 1e5]
        row += [growth(k, th, fb, P * 1e6)[0] for P in cases["powers_MW"]]
        part_a.append(row)
    lo, hi = cases["power_search_MW"]
    part_b = []
    for chi_f in cases["hyp_fuel_coeff_pcm_per_C"]:
        fb = model.Feedback(chi_f * 1e-5, fb0.ac)
        aP = (fb.af * dTf + fb.ac * dTc) * 1e5
        grow = lambda P: growth(k, th, fb, P * 1e6)[0]    # noqa: E731
        if grow(hi) <= 0:
            part_b.append([chi_f, aP, float("nan"), float("nan")])
            continue
        Pc = model.critical_value(grow, lo, hi, tol=1e-8)
        part_b.append([chi_f, aP, Pc, growth(k, th, fb, Pc * 1e6)[1]
                       / (2 * np.pi)])
    return (dTf, dTc, chi_c0, chi_f0, cases["powers_MW"],
            part_a, part_b)
# [end: solve]


def main():
    dTf, dTc, chi_c0, chi_f0, powers, part_a, part_b = solve()
    rep = Report()
    rep.kv("fuel rise per MW (steady)", dTf, ".4f", "K/MW")
    rep.kv("coolant mean rise per MW", dTc, ".4f", "K/MW")
    rep.line()
    rep.line("(A) positive coolant coefficient chi_c, Doppler kept")
    rep.kv("chi_c at zero power coefficient", chi_c0 * 1e5, ".3f",
           "pcm/K")
    rep.line("Largest real part of the eigenvalues (1/s); > 0 is unstable")
    show = [i for i, p in enumerate(powers) if p in (1.0, 10.0, 30.0, 100.0)]
    hdr = ["chi_c pcm/K", "aP pcm/MW"] + [f"{powers[i]:g} MW" for i in show]
    rep.table(hdr, [[r[0], r[1]] + [r[2 + i] for i in show] for r in part_a],
              [".0f", "+.2f"] + ["+.2e"] * len(show))
    rep.line()
    rep.line("(B) positive fuel coefficient chi_f, coolant coefficient kept")
    rep.kv("chi_f at zero power coefficient", chi_f0 * 1e5, ".3f",
           "pcm/K")
    rep.table(["chi_f pcm/K", "aP pcm/MW", "unstable above MW",
               "f at onset Hz"],
              part_b, [".1f", "+.3f", ".4g", ".3f"])
    rep.save("companion/ch13/expected/we8_stability.txt")
    write_csv("diagrams/data/ch13-stab.csv", ["y", "Pc"],
              [[r[0], r[2]] for r in part_b if np.isfinite(r[2])], ".5g")


if __name__ == "__main__":
    main()
