"""Lesson b-rate: the reaction rate per target atom in the HRR positions,
which flux pairs with which cross section (D-904), and what a wrong pairing
costs. Output: expected/l_b_rate.txt
"""
from __future__ import annotations

import math
import os

import common as c
from common import Report, m, data
from homayoun.chapters import load


# [start: solve]
def rate_table():
    """R per target atom; g is the tabulated Westcott g (Lu-176: rebuilt)."""
    rows = []
    for position in ("trap", "trap_centre", "core"):
        p = c.pos(position)
        for nuc in ("Lu-176", "Yb-176", "Cu-63", "Te-130", "Mo-98"):
            s0, i0, g = c.xsd(nuc)
            if nuc == "Lu-176":
                g = m.lu176_g()
            th = g * s0 * p["phi_th"] * c.BARN
            ep = i0 * p["phi_th"] / p["f"] * c.BARN
            rows.append([position, nuc, s0, i0, g, th + ep, th / (th + ep)])
    return rows
# [end: solve]


def pairing():
    """Lu-176 in the trap: right pairing and two wrong ones."""
    p = c.pos("trap")
    g = m.lu176_g()
    s0, i0, _ = c.xsd("Lu-176")
    right = m.rate_capture(s0, i0, g, p)
    phi_m = c.m.handover10()["anl.bol.phi2.trap_vol_avg.axial_avg"]["value"]
    wrong_m = m.rate_capture(s0, i0, g, dict(p, phi_th=phi_m))
    no_g = m.rate_capture(s0, i0, 1.0, p)
    return right, wrong_m, no_g, phi_m


def ch3_rate() -> float:
    """Chapter 3's Lu-176 rate (WE 3-14): thermal only, from its own function."""
    ch3 = load(3, "we14_ngrate")
    return ch3.ng_case("Lu-176", "Lu-177", "Lu", ch3.trap_flux())["rate_atom"]


def f_scan():
    """Lu-176 and Mo-98 rates in the trap as f falls from 35 (empty centre)
    to 10, at the same phi_th: what f alone does to the two rates."""
    p = c.pos("trap")
    rows = []
    for f in (35, 30, 23, 20, 16, 13, 10):
        q = dict(p, f=float(f))
        rows.append([f, c.r_ng("Lu-176", "trap") if f == p["f"] else
                     m.rate_capture(*c.xsd("Lu-176")[:2], m.lu176_g(), q),
                     m.rate_capture(*c.xsd("Mo-98"), q)])
    return rows


def write_csv():
    """diagrams/data/ch25-rates.csv: thermal and epithermal parts of the
    Lu-176 and Mo-98 rates in three positions (per 1e-7 /s and 1e-11 /s)."""
    out = ["position,lu_th,lu_epi,mo_th,mo_epi"]
    for k in ("core", "trap", "trap_centre"):
        p = c.pos(k)
        s0, i0, _ = c.xsd("Lu-176")
        lth = m.lu176_g() * s0 * p["phi_th"] * c.BARN / 1e-7
        lep = i0 * p["phi_th"] / p["f"] * c.BARN / 1e-7
        s0, i0, g = c.xsd("Mo-98")
        mth = g * s0 * p["phi_th"] * c.BARN / 1e-11
        mep = i0 * p["phi_th"] / p["f"] * c.BARN / 1e-11
        out.append(f"{k},{lth:.5g},{lep:.5g},{mth:.5g},{mep:.5g}")
    path = os.path.join(c.HERE, "..", "..", "diagrams", "data", "ch25-rates.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def main():
    r = Report()
    r.line("Flux positions (Chapter 10 hand-over, ANL BOL)")
    rows = []
    for k, p in m.positions().items():
        rows.append([k, p["phi_th"], p["f"], p["phi_th"] / p["f"]])
    r.table(["position", "phi_th", "f", "phi_epi"], rows,
            ["s", ".4e", ".1f", ".3e"])
    r.line("phi_th = n_th v0, n/(cm2 s); phi_epi = phi_th/f per unit lethargy")
    r.line()
    r.kv("Lu-176 Westcott g at 311.15 K", m.lu176_g(), ".4f")
    r.kv("Mo-98, Te-130 g (tabulated, ENDF/B-VII.1)", c.xsd("Mo-98")[2], ".3f")
    r.save("companion/ch25/expected/l_b_rate.txt")
    r = Report()
    r.table(["position", "target", "sig0 b", "I0 b", "g", "R 1/s", "thermal"],
            rate_table(), ["s", "s", ".4g", ".4g", ".3f", ".3e", ".3f"])
    r.line("R = g sig0 phi_th + I0 phi_epi, per target atom; thermal = share")
    r.line()
    right, wrong_m, no_g, phi_m = pairing()
    r.line("Lu-176 in the trap: pairings")
    r.kv("right: g sig0 phi_th + I0 phi_epi", right, ".4e", "1/s")
    r.kv("trap group flux phi_2 = n vbar", phi_m, ".4e", "n/(cm2 s)")
    r.kv("wrong: 2200 m/s sig0 with phi_2", wrong_m, ".4e", "1/s")
    r.kv("   change on the right value", 100 * (wrong_m / right - 1), "+.1f", "%")
    r.kv("wrong: g omitted", no_g, ".4e", "1/s")
    r.kv("   change on the right value", 100 * (no_g / right - 1), "+.1f", "%")
    r3 = ch3_rate()
    r.kv("Chapter 3 (thermal only, Westcott flux)", r3, ".4e", "1/s")
    r.kv("   right value on Ch 3 base", 100 * (right / r3 - 1), "+.1f", "%")
    r.line()
    r.line("Rates at other f with phi_th KEPT (an absorbing target lowers")
    r.line("phi_th and f together, so phi_th/f does not rise)")
    r.table(["f", "R Lu-176", "R Mo-98"], f_scan(), [".0f", ".4e", ".4e"])
    lo, hi = c.pos("core")["f"], c.pos("trap")["f"]
    r.line()
    r.line(f"Same phi_th, f from {hi:g} (trap mean) to {lo:g} (core)")
    for nuc in ("Lu-176", "Mo-98"):
        s0, i0, gg = c.xsd(nuc)
        gg = m.lu176_g() if nuc == "Lu-176" else gg
        q = [m.rate_capture(s0, i0, gg, dict(c.pos("trap"), f=x)) for x in (hi, lo)]
        r.kv(f"{nuc}: rate x", q[1] / q[0], ".2f")
    r.save("companion/ch25/expected/l_b_rate2.txt")
    write_csv()


if __name__ == "__main__":
    main()
