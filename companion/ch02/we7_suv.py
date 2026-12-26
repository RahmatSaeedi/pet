"""WE 2-7 (M): uncertainty budget of an SUV measurement and the bias of an
unsubtracted syringe residual (eq-ch02-suv, eq-ch02-unc-prop).

Our centre calibrates its scanner with its own dose calibrator. A constant
error of that calibrator is then in the image concentration and in the injected
activity alike, and cancels in one SUV. In a centre whose scanner was
calibrated with another instrument it does not cancel. Components are teaching
values (suv_budget.components, A-027); the residual fraction is a teaching
value (teach02.syringe_residual, A-034).
"""
from __future__ import annotations

import math

import model
from inputs import data
from homayoun.report import Report


# [start: solve]
def solve():
    """{nuclide: {component: relative 1-sigma}} of one SUV in our centre, the
    calibrator's own error, and the syringe residual."""
    c = data.reg("suv_budget.components")
    m = data.reg("pet_protocol.body_mass_kg")
    out = {}
    for nuc in ("F-18", "Ga-68"):
        lam = math.log(2) / data.half_life(nuc, "min")
        out[nuc] = {"scanner calibration": c["scanner_calibration"],
                    "scanner drift": c["cross_calibration_drift"],
                    "body mass": c["weight_kg"] / m,
                    "clocks": lam * c["clock_offset_min"]}
    f_res = data.reg("teach02.syringe_residual")    # A-034
    return out, c["dose_calibrator"], f_res


def totals(comp, e_dc):
    """One SUV in our centre; in a centre where the calibrator does not cancel;
    the change between two scans in one centre; and between the two centres."""
    ours = model.quadrature(*comp.values())
    theirs = model.quadrature(ours, e_dc)
    same = math.sqrt(2) * model.quadrature(
        *(v for k, v in comp.items() if k != "scanner calibration"))
    return ours, theirs, same, model.quadrature(ours, theirs)
# [end: solve]


def main():
    out, e_dc, f_res = solve()
    r = Report()
    r.table(["component (1 sigma)", "F-18 %", "Ga-68 %"],
            [[k, 100 * out["F-18"][k], 100 * out["Ga-68"][k]]
             for k in out["F-18"]], ["s", ".2f", ".2f"])
    r.kv("dose calibrator, constant error", 100 * e_dc, ".0f",
         "% (cancels in our centre)")
    r.line()
    names = ["one SUV, our centre", "one SUV, scanner calibrated elsewhere",
             "change, both scans in one centre", "change, one scan in each centre"]
    tot = {n: totals(v, e_dc) for n, v in out.items()}
    r.table(["combined (1 sigma)", "F-18 %", "Ga-68 %"],
            [[nm, 100 * tot["F-18"][i], 100 * tot["Ga-68"][i]]
             for i, nm in enumerate(names)], ["s", ".2f", ".2f"])
    r.kv("change between two centres like ours (F-18)",
         100 * math.sqrt(2) * tot["F-18"][0], ".1f", "%")
    r.line()
    r.kv("syringe residual fraction", 100 * f_res, ".1f", "%")
    r.kv("SUV if it is not subtracted", -100 * f_res, ".1f", "%")
    # the follow-up scan of WE 2-7: 4.8 reported after 6.0, syringe not subtracted
    back = 4.8 / (1 - f_res)
    r.kv("SUV 4.8 with the residual subtracted", back, ".2f")
    r.kv("ratio to the first scan (6.0)", back / 6.0, ".2f")
    q = data.reg("suv_budget.qiba_fdg")
    r.line()
    r.kv("true change with 95 % confidence, FDG SUVmax (QIBA)",
         f"+{q['increase_pct']} / -{q['decrease_pct']}", unit="%")
    r.save("companion/ch02/expected/we7_suv.txt")


if __name__ == "__main__":
    main()
