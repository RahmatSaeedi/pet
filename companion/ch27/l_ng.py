"""Lessons 6-7: (n,gamma) Mo-99, specific activity and the generator consequence."""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve(t_d: float | None = None):
    t_d = float(data.reg("ch27.ng_irradiation_days")) if t_d is None else t_d
    xs = c.ND["neutron_xs"]["nuclides"]["Mo-98"]
    s0, i0 = float(xs["sigma_g"]["value"]), float(xs["I_g"]["value"])
    ho = c.trap_flux_handover()
    phi = float(ho["anl.bol.phi_th.trap_vol_avg.axial_avg"])      # n_th v0
    f = float(data.reg("spectra06.f_ratio")[0])                     # water-filled trap, mean (Ch 17)
    rate = model.ng_rate_per_atom(s0, i0, phi, f)
    th_share = s0 * phi / (s0 * phi + i0 * phi / f)
    mo_w = float(c.ND["atomic_weight"]["Mo"]["value"])
    n_g = model.atoms_per_gram(data.abundance("Mo-98"), mo_w)
    sa = model.specific_activity_ng(rate, n_g, c.LAM_MO, t_d * 86400.0)
    sa_sat = rate * n_g
    en = float(data.reg("ch27.ng_enrichment_mo98"))
    n_enr = model.atoms_per_gram(en, 97.9)   # molar mass ~ Mo-98 (97.905 u)
    sa_enr = model.specific_activity_ng(rate, n_enr, c.LAM_MO, t_d * 86400.0)
    cf = model.carrier_free_sa(98.9077, c.LAM_MO)
    return dict(s0=s0, i0=i0, phi=phi, f=f, rate=rate, th_share=th_share,
                n_g=n_g, sa=sa, sa_sat=sa_sat, sa_enr=sa_enr, cf=cf, t_d=t_d)
# [end: solve]


def fission_sa(t_d: float) -> dict:
    """Specific activity of the molybdenum that fission itself makes: Mo-99 and the
    stable Mo-97, 98, 100 (cumulative yields; the slow Zr-97 makes Mo-97 arrive a little later,
    left out). No molybdenum from the target or the process is counted."""
    t = t_d * 86400.0
    n99 = c.Y_MO * model.saturation_fraction(c.LAM_MO, t) / c.LAM_MO
    st = {n: model.yield_cum(f"Mo-{n}") for n in (97, 98, 100)}
    grams = (n99 * 98.9077 + sum(n * y * t for n, y in st.items())) / model.avogadro()
    atoms = n99 + sum(st.values()) * t
    return dict(y_st=sum(st.values()), share=n99 / atoms, sa=c.LAM_MO * n99 / grams)


def main():
    s = solve()
    r = Report()
    r.line("Lessons 6-7: Mo-98(n,gamma)Mo-99 in the flux trap")
    r.kv("sigma_0 (2200 m/s) of Mo-98", s["s0"], ".3f", "b")
    r.kv("I_0 of Mo-98", s["i0"], ".2f", "b")
    r.kv("trap phi_th = n_th v0 (Ch 10)", s["phi"], ".4e", "n/cm2/s")
    r.kv("flux ratio f (water-filled trap, Ch 17)", s["f"], ".0f")
    r.kv("rate per Mo-98 atom", s["rate"], ".4e", "1/s")
    r.kv("share of the rate from sigma_0 term", s["th_share"], ".3f")
    r.kv("Mo-98 atoms per gram natural Mo", s["n_g"], ".4e", "1/g")
    r.kv("A/m at saturation", s["sa_sat"] / c.CI, ".3f", "Ci/g")
    r.kv(f"A/m after {s['t_d']:.0f} d", s["sa"] / c.CI, ".3f", "Ci/g")
    r.kv("A/m, 98 % Mo-98 target", s["sa_enr"] / c.CI, ".3f", "Ci/g")
    r.kv("carrier-free Mo-99", s["cf"] / c.CI, ".4g", "Ci/g")
    r.kv("carrier-free / (n,gamma) A/m", s["cf"] / s["sa"], ".3g")
    r.kv("fission SA bound (published)", float(data.reg("nea27.sa_fission_min")), ".0f", "Ci/g")
    r.line()
    # Mo mass that carries 1 six-day curie (EOP 4.545 Ci)
    eop = model.from_six_day(1.0, c.T_MO_H)
    m_ng = eop / (s["sa"] / c.CI)
    m_fis = eop / float(data.reg("nea27.sa_fission_min"))
    r.kv("EOP activity of 1 six-day Ci", eop, ".3f", "Ci")
    r.kv("Mo mass for it, (n,gamma) natural", m_ng, ".3f", "g")
    r.kv("Mo mass for it, fission (>= SA)", m_fis * 1000.0, ".3f", "mg (upper)")
    r.kv("world week 10 000: Mo mass (n,gamma)", m_ng * c.DEMAND_WEEK / 1000.0, ".1f", "kg")
    r.line()
    r.line("Fission makes Mo-97, 98 and 100 beside Mo-99 (5 d, end of irradiation)")
    x = fission_sa(5.0)
    r.kv("stable Mo atoms per fission", x["y_st"], ".4f")
    r.kv("share of the Mo atoms that is Mo-99", x["share"], ".3f")
    r.kv("specific activity, no other Mo", x["sa"] / c.CI, ".0f", "Ci/g")
    r.kv("against 'more than 10 000'", x["sa"] / c.CI / 1.0e4, ".1f")
    r.save("companion/ch27/expected/l_ng.txt")


if __name__ == "__main__":
    main()
