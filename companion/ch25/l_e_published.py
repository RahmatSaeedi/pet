"""One published measurement beside the model of the chapter, and the two
published partial cross sections that bear on its branches.

Source, opened in full 2026-12-23: Dash, Pillai and Knapp, Nucl. Med. Mol.
Imaging 49 (2015) 85, doi 10.1007/s13139-014-0315-z (PMC4463871):
  * 82 % Lu-176, phi_th = 1.2e14 n/(cm2 s), 21 d: 1108 +- 24 GBq/mg measured;
    the review's own calculation gives 1142 GBq/mg with a rate factor k = 2.5
    (R = k sigma0 phi_th; it quotes 1.5 to 2.5 for k). f and the neutron
    temperature are not given.
  * Table 2: Lu-175(n,g) 16.7 b to the 3.66 h isomer, 6.6 b to the ground
    state; Lu-176(n,g)Lu-177m 2.8 b (about 2 b in its text).
Output: expected/l_e_published.txt
"""
from __future__ import annotations

import numpy as np

import common as c
from common import Report, m, data

MEAS, MEAS_U, REVIEW_K, REVIEW_CALC = 1108.0, 24.0, 2.5, 1142.0
THETA, PHI, T_D = 0.82, 1.2e14, 21.0
S_ISO175, S_GND175, S_177M = 16.7, 6.6, 2.8


# [start: solve]
def lu_case(theta, phi, T_d, f=23.0, k=None):
    """[Lu-175, Lu-176, Lu-177, Lu-177m] at EOB for a flux phi. k = None: the
    chapter's rate with its own f; otherwise R = k sigma0 phi."""
    sc = c.lu_direct()
    s0, i0, _ = c.xsd("Lu-176")
    p = dict(sc["p"], phi_th=phi, f=f)
    r176 = (m.rate_capture(s0, i0, sc["g"], p) if k is None
            else k * s0 * c.BARN * phi)
    s175, i175, g175 = c.xsd("Lu-175")
    sc.update(r176=r176, r175=m.rate_capture(s175, i175, g175, p),
              burn=sc["sigma177"] * c.BARN * phi)
    n = c.lu_network(sc).advance([1 - theta, theta, 0, 0], T_d * c.DAY, True)
    return r176 / (s0 * c.BARN * phi), n
# [end: solve]


def main():
    r = Report()
    r.line("Published: 82 % Lu-176, 1.2e14, 21 d: 1108 +- 24 GBq/mg")
    rows = []
    for name, f, k in (("chapter, f = 23", 23.0, None), ("chapter, f = 40", 40.0, None),
                       ("chapter, no epithermal", 1e12, None),
                       ("k = 2.0", 23.0, 2.0), ("k = 2.5 (review)", 23.0, 2.5)):
        kk, n = lu_case(THETA, PHI, T_D, f, k)
        sa = c.sa_lu_left(n)
        rows.append([name, kk, sa, 100 * (sa / MEAS - 1)])
    r.table(["case", "R/(s0 phi)", "GBq/mg left", "vs measured %"], rows,
            ["s", ".3f", ".0f", "+.0f"])
    _, n = lu_case(THETA, PHI, T_D)
    r.kv("lutetium left, f = 23", float(np.sum(n)), ".3f")
    r.line()
    # the Lu-175 branch from the partial cross sections
    frac = S_ISO175 / (S_ISO175 + S_GND175)
    r.kv("Lu-175: isomer share from 16.7 and 6.6 b", frac, ".3f")
    sc = c.lu_direct()
    for name, th in (("natural", data.abundance("Lu-176")), ("60 %", 0.60)):
        a = c.lu_atoms(sc, th)
        base = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
        s2 = dict(sc)
        net = c.lu_network(s2)
        old = 1.0 - m.act("lu175_isomer_population")
        feed = {(1, 2): s2["r176"] * (1 - s2["bm"]), (1, 3): s2["r176"] * s2["bm"],
                (0, 1): s2["r175"] * (1.0 - frac)}
        net = m.Network(["Lu-175", "Lu-176", "Lu-177", "Lu-177m"],
                        [0.0, 0.0, s2["lam177"], s2["lam177m"]],
                        [s2["r175"], s2["r176"], s2["burn"], 0.0], feed,
                        {(3, 2): s2["lam177m"] * s2["it_br"]})
        new = net.advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
        ref_new = sc["r175"] * (1 - frac) * a["n175"] / (sc["r176"] * a["n176"])
        ref_old = sc["r175"] * old * a["n175"] / (sc["r176"] * a["n176"])
        r.kv(f"{name}: refill of Lu-176 / its loss, start", 100 * ref_old, ".1f",
             f"% -> {100 * ref_new:.1f} %")
        r.kv(f"{name}: 7 d activity changes by", 100 * (new[2] / base[2] - 1), "+.2f", "%")
    r.line()
    # the isomer branch
    s0 = c.xsd("Lu-176")[0]
    from l_f_isomer import isomer_ratio
    base = isomer_ratio(7)
    b28 = S_177M / s0
    r.kv("Lu-177m: branch from 2.8 b / 2020 b", b28, ".5f")
    r.kv("   7 d ratio with it", base * b28 / sc["bm"], ".2e")
    r.kv("   cross section equal to our calibrated branch", sc["bm"] * s0, ".1f", "b")
    r.save("companion/ch25/expected/l_e_published.txt")


if __name__ == "__main__":
    main()
