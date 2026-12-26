"""Lesson 6-g: the Hogdahl convention tested against a direct integral of
sigma(E) phi(E) over the illustrative in-core spectrum, for four monitors
whose capture curve is rebuilt from resonance parameters."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report
import lesson_spectrum as ls

NUC = ["Au-197", "Co-59", "In-115", "Lu-176"]


# [start: solve]
def rates(nuc, pos, t_k):
    r = inp.resonances(nuc)
    top = min(1.0e3, max(x[0] for x in r["rows"]) * 1.2)
    e = np.unique(np.concatenate([np.logspace(-5, math.log10(top), 8001),
                                  m.log_grid(0.01, top, r["rows"], 100, 300)]))
    sig = m.doppler_capture(e, r["rows"], r["awr"], r["spin"], t_k)
    phi = ls.spectrum(pos, e, t_k)["total"]
    direct = m.trapz(sig * phi, e) * m.BARN
    s0 = float(m.doppler_capture(np.array([m.E0]), r["rows"], r["awr"],
                                 r["spin"], t_k)[0])
    i0 = m.resonance_integral(e, sig, inp.conv("E_cd_eV"), top)
    g = m.westcott_g_resonances(r["rows"], r["awr"], r["spin"], t_k)
    phi_e = pos["phi_th"] / pos["f"]
    hog = m.hogdahl_rate(s0, i0, pos["phi_th"], phi_e)
    hog_g = m.hogdahl_rate(g * s0, i0, pos["phi_th"], phi_e)
    th_share = s0 * pos["phi_th"] * m.BARN / hog
    # Westcott: phi_W = n v0 read by a 1/v detector over the whole spectrum
    phi_w = m.trapz(phi * np.sqrt(m.E0 / e), e)
    tail = m.ri_1v_tail(1.0, inp.conv("E_cd_eV"))          # 2 sqrt(E0/E_Cd)
    s0_w = 2.0 / math.sqrt(math.pi) * (i0 - tail * s0) / s0
    r_sqrt = math.sqrt(math.pi) / 2.0 * phi_e / phi_w
    west = phi_w * s0 * m.westcott_rate_per_nv0(g, r_sqrt, s0_w) * m.BARN
    return dict(nuc=nuc, s0=s0, i0=i0, g=g, direct=direct, hog=hog,
                hog_g=hog_g, th=th_share, phi_w=phi_w, s0_w=s0_w,
                r_sqrt=r_sqrt, west=west)


def solve():
    t = inp.reg("hrr.inlet_temperature") + 273.15
    pos = inp.position("in-core")
    return t, pos, [rates(n, pos, t) for n in NUC]
# [end: solve]


def main():
    t, pos, rows = solve()
    r = Report()
    r.line(f"in-core teaching position: phi_th {pos['phi_th']:.2e}, f = "
           f"{pos['f']:g}, T = {t:.2f} K")
    r.line("rates per target atom (1/s); levels rebuilt at T, E < 1 keV")
    r.line()
    r.table(["nuclide", "sig0 b", "I0 b", "g(T)", "direct", "Hogdahl", "diff %",
             "with g", "diff %"],
            [[x["nuc"], x["s0"], x["i0"], x["g"], x["direct"], x["hog"],
              100 * (x["hog"] / x["direct"] - 1), x["hog_g"],
              100 * (x["hog_g"] / x["direct"] - 1)] for x in rows],
            ["s", ".4g", ".4g", ".3f", ".3e", ".3e", "+.1f", ".3e", "+.1f"])
    r.line()
    r.table(["nuclide", "thermal share (Hogdahl)"],
            [[x["nuc"], x["th"]] for x in rows], ["s", ".3f"])
    r.line()
    w = rows[0]
    r.line("Westcott convention on the same spectrum")
    r.kv("phi_W = n v0 (whole spectrum, 1/v reading)", w["phi_w"], ".4e")
    r.kv("phi_th (sub-cadmium part, Hogdahl)", pos["phi_th"], ".4e")
    r.kv("epithermal index r sqrt(T/T0)", w["r_sqrt"], ".5f")
    r.kv("(sqrt(pi)/2) / f", math.sqrt(math.pi) / 2 / pos["f"], ".5f")
    r.table(["nuclide", "s0", "g + r s", "Westcott", "diff %"],
            [[x["nuc"], x["s0_w"], x["g"] + x["r_sqrt"] * x["s0_w"], x["west"],
              100 * (x["west"] / x["direct"] - 1)] for x in rows],
            ["s", ".4g", ".4f", ".3e", "+.1f"])
    r.line("s0 = (2/sqrt(pi)) (I0 - 2 sqrt(E0/E_Cd) sigma0) / sigma0; diff vs direct")
    r.save("companion/ch06/expected/lesson_conventions.txt")


if __name__ == "__main__":
    main()
