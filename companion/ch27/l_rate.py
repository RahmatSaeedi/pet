"""Lesson 1: from fission rate to the activity of one fission product."""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    p_w = 1.0e6                                    # one megawatt of fission
    f_rate = model.fission_rate(p_w, c.FPJ)        # fissions per second
    lam, y = c.LAM_MO, c.Y_MO
    rows = []
    for t_d in (1.0, 3.0, 5.0, 7.0, 14.0, 28.0):
        frac = model.saturation_fraction(lam, t_d * 86400.0)
        a = model.activity_growth(f_rate, y, lam, t_d * 86400.0)
        rows.append((t_d, frac, a / c.CI))
    a_sat = f_rate * y / c.CI
    y_ind = model.yield_ind("Mo-99")
    return f_rate, a_sat, rows, y_ind
# [end: solve]


def burnout_bound():
    """Size of the neglected Mo-99 burn-up term (U-265: no evaluated sigma of
    Mo-99 in the book data, so only a bound is possible)."""
    phi = float(c.trap_flux_handover()["anl.bol.phi_th.trap_vol_avg.axial_avg"])
    b_cm2 = 1.0e-24
    sig_mo98 = float(c.ND["neutron_xs"]["nuclides"]["Mo-98"]["sigma_a"]["value"])
    return dict(phi=phi, sig_equal=c.LAM_MO / phi / b_cm2,
                sig_1pct=0.01 * c.LAM_MO / phi / b_cm2, sig_mo98=sig_mo98,
                eff_10x=10.0 * sig_mo98 * b_cm2 * phi / c.LAM_MO)


def main():
    f_rate, a_sat, rows, y_ind = solve()
    r = Report()
    r.line("Lesson 1: Mo-99 from one megawatt of fission power")
    r.kv("fissions per second per MW", f_rate, ".3e", "1/s")
    r.kv("Mo-99 cumulative yield (U-235)", c.Y_MO, ".6f")
    r.kv("Mo-99 decay constant", c.LAM_MO, ".4e", "1/s")
    r.kv("saturation activity F Y", a_sat, ".0f", "Ci per MW")
    r.line()
    r.table(["T d", "1-exp(-lam T)", "A(T) Ci/MW"], [list(x) for x in rows],
            [".0f", ".4f", ".0f"])
    r.line()
    r.kv("Mo-99 independent yield", y_ind, ".6f")
    r.kv("cumulative / independent", c.Y_MO / y_ind, ".1f")
    r.line()
    b = burnout_bound()
    r.line("Mo-99 neutron burn-up: how large would sigma have to be?")
    r.kv("highest book flux, trap phi_th = n_th v0", b["phi"], ".4e", "n/cm2/s")
    r.kv("sigma at which sigma*phi equals lambda", b["sig_equal"], ".3e", "b")
    r.kv("sigma that raises removal rate by 1 %", b["sig_1pct"], ".1f", "b")
    r.kv("Mo-98 sigma_a in the book data (comparison)", b["sig_mo98"], ".3f", "b")
    r.kv("removal-rate increase if sigma = 10 x Mo-98", b["eff_10x"] * 100, ".4f", "%")
    r.save("companion/ch27/expected/l_rate.txt")


if __name__ == "__main__":
    main()
