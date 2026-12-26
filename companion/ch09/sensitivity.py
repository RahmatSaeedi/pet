"""Chapter 9 lesson g: sensitivity of the LEU cell k_inf to its inputs.
Relative sensitivity S = (dk/k)/(dx/x) by one-sided +1 % steps (A-172):
nu, thermal sigma_f and sigma_gamma of U-235, thermal sigma_a of U-238,
the U-238 effective resonance integral, water and Al thermal absorption,
and the moderator slowing-down power (xi Sigma_p of the cell)."""
from __future__ import annotations

from common import bell_fit, four_factor, meat_anl, model, reg
from homayoun.report import Report


def k_with(**c):
    """Four factors with multiplicative changes c applied (see solve)."""
    meat = meat_anl("leu")
    d = four_factor("leu", meat, bell=bell_fit())
    eta, f, p, eps = d["eta"], d["f"], d["p"], d["eps"]
    tr = d["cp"]["regions"]
    w = tr["widths"]
    avg = d["cp"]["avg"]
    g3 = reg("hrr_lattice.xs3g_leu")[2]
    sf5 = g3[1] * c.get("sf5", 1.0)
    sg5 = (g3[0] - g3[1]) * c.get("sg5", 1.0)
    sa8 = g3[2] * c.get("sa8", 1.0)
    nu = c.get("nu", 1.0)
    n5, n8 = meat["N5"], meat["N8"]
    eta = eta * nu * (sf5 / g3[1]) * (n5 * g3[0] + n8 * g3[2]) \
        / (n5 * (sf5 + sg5) + n8 * sa8)
    # thermal utilization with the CP flux shape held fixed
    # the printed set gives only the relative change; the level is the cell's own
    sa_u = tr["sa_u"] * (n5 * (sf5 + sg5) + n8 * sa8) / (n5 * g3[0] + n8 * g3[2])
    sa_al_m = tr["sa"][0] - tr["sa_u"]
    rest = [tr["sa"][1] * c.get("al", 1.0) * avg[1] * w[1],
            tr["sa"][2] * c.get("water", 1.0) * avg[2] * w[2],
            tr["sa"][3] * avg[3] * w[3]]
    fu = sa_u * avg[0] * w[0]
    f = fu / (fu + sa_al_m * c.get("al", 1.0) * avg[0] * w[0] + sum(rest))
    # resonance escape: ln p scales with I / (xi Sigma_p)
    p = p ** (c.get("ires", 1.0) / c.get("xis", 1.0))
    return model.k_four(eta, f, p, eps)


# [start: solve]
def solve():
    h = reg("ch09.sens_step")
    k0 = k_with()
    names = [("nu", "nu-bar U-235"), ("sf5", "sigma_f U-235 (th)"),
             ("sg5", "sigma_gamma U-235 (th)"), ("sa8", "sigma_a U-238 (th)"),
             ("ires", "I_eff U-238"), ("water", "Sigma_a water (th)"),
             ("al", "Sigma_a Al (th)"), ("xis", "xi Sigma_p of the cell")]
    rows = []
    for key, lab in names:
        k1 = k_with(**{key: 1.0 + h})
        rows.append((lab, (k1 / k0 - 1.0) / h))
    rows.sort(key=lambda x: -abs(x[1]))
    return k0, h, rows
# [end: solve]


def main():
    k0, h, rows = solve()
    r = Report()
    r.kv("k_inf of the LEU cell (equivalence p)", k0, ".5f")
    r.kv("relative step of each input", h, ".2f")
    r.table(["input", "S = (dk/k)/(dx/x)"], [list(x) for x in rows],
            ["s", "+.4f"])
    r.save("companion/ch09/expected/sensitivity.txt")


if __name__ == "__main__":
    main()
