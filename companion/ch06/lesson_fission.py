"""Lesson 6-f: thermal fission constants of U-235 (ENDF/B-VIII.0 MF1/MT458
energy release, nu-bar) and what they mean for the 10 MW HRR."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun import data
from homayoun.report import Report

EV_J = 1.602176634e-19          # J per eV (SI exact)


# [start: solve]
def solve():
    er = inp.u235()["energy_release_MeV"]
    comp = [(k, float(v["value"]), v["note"]) for k, v in er.items()]
    e_rec = float(er["ER"]["value"])            # total less neutrinos, MeV
    fis_per_j = 1.0 / (e_rec * 1e6 * EV_J)
    p_w = float(inp.reg("hrr.power")) * 1e6
    rate = p_w * fis_per_j
    alpha_ = inp.xs("U-235", "sigma_g") / inp.xs("U-235", "sigma_f")
    m235 = inp.isotope_mass("U-235")
    g_per_mwd = 1e6 * 86400 * fis_per_j * m235 / m.NA       # fission only
    nu = float(inp.u235()["nu_bar_thermal"]["value"])
    return dict(comp=comp, e_rec=e_rec, fis_per_j=fis_per_j,
                bench=float(data.reg("hrr.fissions_per_joule")), rate=rate,
                alpha=alpha_, g_fis=g_per_mwd, g_burn=g_per_mwd * (1 + alpha_),
                nu=nu, neutrons=rate * nu)
# [end: solve]


def main():
    x = solve()
    r = Report()
    r.line("U-235 thermal fission energy release, ENDF/B-VIII.0 (MeV)")
    r.table(["term", "MeV", "meaning"], [list(c) for c in x["comp"]],
            ["s", ".4g", "s"])
    r.line()
    r.kv("recoverable energy used (ER)", x["e_rec"], ".3f", "MeV")
    r.kv("fissions per joule", x["fis_per_j"], ".4e", "1/J")
    r.kv("benchmark convention (TECDOC-233)", x["bench"], ".2e", "1/J")
    r.kv("energy per fission implied by it", 1 / (x["bench"] * EV_J) / 1e6, ".1f", "MeV")
    r.kv("fission rate at 10 MW", x["rate"], ".4e", "1/s")
    r.kv("neutrons born per second", x["neutrons"], ".4e", "1/s")
    r.kv("alpha = sigma_g / sigma_f (2200 m/s)", x["alpha"], ".4f")
    r.kv("U-235 fissioned per MWd", x["g_fis"], ".4f", "g")
    r.kv("U-235 destroyed per MWd (1+alpha)", x["g_burn"], ".4f", "g")
    r.save("companion/ch06/expected/lesson_fission.txt")


if __name__ == "__main__":
    main()
