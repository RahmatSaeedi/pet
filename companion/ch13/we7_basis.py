"""WE 13-7 (M): on what temperature range were the PARET coefficients based?

ANL's PARET model of the LEU core (TECDOC-643 G-1 Table 34) used
1.082e-2 $/C (coolant temperature), 0.4047 $/% void and 3.31e-3 $/C
(Doppler) without saying over which range. From ANL's own k tables
(Tables 4-6) we compute the mean coefficient from 38 C to each tabulated
temperature (or density), in dollars with the ANL beta_eff, and find the
range whose mean matches each published value.
"""
from __future__ import annotations

from common import data, dollar, model
from homayoun.report import Report


# [start: solve]
def mean_rows(x, k, x0, dx_of, pub, D):
    """Mean coefficient ($ per unit) from x0 to each row beyond it."""
    i0 = x.index(x0)
    rows = []
    for xi, ki in zip(x, k):
        dx = dx_of(xi)
        if dx > 0:                                # skip base and cold side
            c = -model.drho_from_k(k[i0], ki) / dx / D
            rows.append((xi, dx, c, c / pub - 1.0))
    return rows


def solve():
    D, p = dollar(), data.reg("hrr_safety13.paret_coeff_leu")
    t = lambda n: data.reg(f"hrr_safety13.anl_{n}_leu")     # noqa: E731
    dT = lambda T: T - 38.0                                 # noqa: E731
    void = lambda r: (0.993 - r) / 0.993 * 100.0            # noqa: E731
    w, f, d = t("water_temp"), t("fuel_temp"), t("water_density")
    cT, cD = p["coolant_temp_dollar_per_C"], p["doppler_dollar_per_C"]
    cV = p["void_dollar_per_pct"]
    return {"water T": (cT, mean_rows(w["T_C"], w["keff"], 38, dT, cT, D)),
            "Doppler": (cD, mean_rows(f["T_C"], f["keff"], 38, dT, cD, D)),
            "void": (cV, mean_rows(d["rho_gcm3"], d["keff"], 0.993, void,
                                   cV, D))}
# [end: solve]


def main():
    out = solve()
    rep = Report()
    for name in ("water T", "Doppler"):
        pub, rows = out[name]
        rep.line(f"{name}: PARET value {pub:.4g} $/C; mean 38 C -> T")
        rep.table(["T C", "mean $/C", "vs PARET"],
                  [[r[0], r[2], r[3]] for r in rows],
                  [".0f", ".4e", "+.3f"])
        rep.line()
    pub, rows = out["void"]
    rep.line(f"void: PARET value {pub:.4g} $/% ; mean from 0.993 g/cm3")
    rep.table(["rho g/cm3", "void %", "mean $/%", "vs PARET"],
              [list(r) for r in rows], [".3f", ".2f", ".4f", "+.3f"])
    rep.save("companion/ch13/expected/we7_basis.txt")


if __name__ == "__main__":
    main()
