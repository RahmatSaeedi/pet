"""Worked example 31-5 (N): a k0 determination of cobalt with a gold
comonitor at the in-core position, checked against a route that uses neither
f, alpha nor Q0.

The "measured" specific count-rate ratio is manufactured from the Chapter 6
direct integral of sigma(E) phi(E) (resonance-rebuilt cross sections, composite
spectrum). The analyst then applies the k0 formula with library data (Q0 from
data/nuclear.d/ch06.yml, k0 from first principles) and with the Westcott
route (g, s0, r). What differs between the routes is the PHYSICS of the
epithermal term and the DATA of the cross-section.
Output: expected/we_k0.txt
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, data, load, m

m6 = load(6, "model")
inp6 = load(6, "inputs")
lc6 = load(6, "lesson_conventions")
ls6 = load(6, "lesson_spectrum")


# [start: cadmium]
def cadmium_ratio(nuc, pos, t_k, e_cd=0.5):
    """Bare rate over the rate above the cut-off energy, both integrated over
    the Chapter 6 spectrum; an ideal cover removes everything below e_cd."""
    r = inp6.resonances(nuc)
    top = min(1.0e3, max(x[0] for x in r["rows"]) * 1.2)       # as in Chapter 6
    e = np.unique(np.concatenate([np.logspace(-5, math.log10(top), 8001), [e_cd],
                                  m6.log_grid(0.01, top, r["rows"], 100, 300)]))
    y = (m6.doppler_capture(e, r["rows"], r["awr"], r["spin"], t_k)
         * ls6.spectrum(pos, e, t_k)["total"])
    above = e >= e_cd
    return m6.trapz(y, e) / m6.trapz(y[above], e[above])
# [end: cadmium]


# [start: analyse]
def analyse(ratio_meas, k0, f, q0_au, q0_x):
    """w_x / w_Au from the measured specific-activity ratio (k0 route)."""
    return m.conc_k0(ratio_meas, 1.0, k0, f, q0_au, q0_x)
# [end: analyse]


def main():
    t_k = inp6.reg("hrr.inlet_temperature") + 273.15
    pos = inp6.position("in-core")
    au = lc6.rates("Au-197", pos, t_k)
    co = lc6.rates("Co-59", pos, t_k)
    a_au, a_co = c.analyte("Au-198"), c.analyte("Co-60")
    na = data.constant("NA_per_mol")
    # truth: specific count rate per unit mass fraction, equal efficiencies
    def asp(a, r):
        return na * a["th"] * a["gam"] / a["M"] * r
    true_ratio = asp(a_co, co["direct"]) / asp(a_au, au["direct"])
    w_true = 1.0                        # the input mass-fraction ratio
    rep = Report()
    rep.line("in-core teaching position: f = %g (Chapter 6 spectrum)" % pos["f"])
    f26 = c.position("in-core_fuel_avg")["f"]
    rep.line("f of the Chapter 6 spectrum equals the Chapter 26 key f: %s (%g)"
             % (abs(pos["f"] - f26) < 1e-12, f26))
    rep.kv("k0,Au(Co-60) from library data", c.k0("Co-60"), ".5f")
    rep.kv("direct-integral rate ratio Co/Au", co["direct"] / au["direct"], ".5f")
    rep.kv("measured specific-activity ratio A_Co/A_Au (w ratio 1)", true_ratio, ".6e")
    rep.line()
    q_au_lib = m.q0_of(a_au["s0"], a_au["i0"])
    q_co_lib = m.q0_of(a_co["s0"], a_co["i0"])
    q_au_re, q_co_re = au["i0"] / au["s0"], co["i0"] / co["s0"]
    # two data sets, each with ITS OWN k0 and Q0 (a mixed set gave a hybrid row):
    #   library : Atlas sigma0 (Au 98.65 b, Co 37.18 b), k0 = c.k0
    #   rebuilt : sigma0 of the resonance-rebuilt cross sections of Ch 6 rates()
    k0_lib = c.k0("Co-60")
    k0_re = k0_lib * (co["s0"] / au["s0"]) / (a_co["s0"] / a_au["s0"])
    rep.kv("sigma0 Au, Co of the library (b)", a_au["s0"], ".4f")
    rep.kv("  Co", a_co["s0"], ".4f")
    rep.kv("sigma0 Au, Co of the rebuilt cross sections (b)", au["s0"], ".4f")
    rep.kv("  Co", co["s0"], ".4f")
    rep.kv("k0,Au(Co-60), library sigma0", k0_lib, ".5f")
    rep.kv("k0,Au(Co-60), rebuilt sigma0", k0_re, ".5f")
    rows = []
    for name, k0x, q1, q2 in (("library k0, library Q0", k0_lib, q_au_lib, q_co_lib),
                              ("rebuilt k0, rebuilt Q0", k0_re, q_au_re, q_co_re)):
        w = analyse(true_ratio, k0x, pos["f"], q1, q2)
        rows.append([name, k0x, q1, q2, w, (w / w_true - 1) * 100])
    rep.table(["Hogdahl, f = %g" % pos["f"], "k0", "Q0 Au", "Q0 Co", "w est", "bias %"],
              rows, ["s", ".5f", ".3f", ".3f", ".5f", "+.2f"])
    d_data = rows[0][-1] - rows[1][-1]
    rep.kv("data effect (library minus rebuilt Hogdahl), percentage points", d_data, ".2f")
    rep.line("bias = (w est / w true - 1) x 100, base: the true mass ratio (1)")
    rep.line()
    # Westcott route on the same measured ratio
    s0au, s0co = au["s0"], co["s0"]
    rr = au["r_sqrt"]
    fw_au = au["g"] + rr * au["s0_w"]
    fw_co = co["g"] + rr * co["s0_w"]
    pred = asp(a_co, co["west"]) / asp(a_au, au["west"])
    w_w = true_ratio / pred
    rep.kv("Westcott: g + r s0 for Au, Co", fw_au, ".4f")
    rep.kv("  Co", fw_co, ".4f")
    rep.kv("Westcott route estimate of w ratio", w_w, ".5f")
    rep.kv("Westcott bias (base: true mass ratio)", (w_w - 1) * 100, "+.2f")
    # the step-by-step closure of the printed arithmetic (rebuilt data set)
    w_hand = true_ratio / k0_re * fw_au / fw_co
    rep.kv("hand closure: A ratio / k0(rebuilt) x (g+rs)Au / (g+rs)Co", w_hand, ".5f")
    w_lib_w = true_ratio / c.k0("Co-60") * fw_au / fw_co
    rep.kv("same with the LIBRARY k0 (mixed data sets, not used)", w_lib_w, ".5f")
    rep.kv("  its bias (percent)", (w_lib_w - 1) * 100, "+.2f")
    rep.line()
    rows = []
    f_lo = 5.0
    for f_try in (4.0, f_lo, pos["f"], 6.0, 7.0):
        w = analyse(true_ratio, c.k0("Co-60"), f_try, q_au_lib, q_co_lib)
        rows.append([f_try, w, (w - 1) * 100])
    rep.table(["f used", "w est", "bias %"], rows, [".1f", ".5f", "+.2f"])
    from scipy.optimize import brentq
    f_eff = brentq(lambda f: analyse(true_ratio, c.k0("Co-60"), f, q_au_lib,
                                     q_co_lib) - 1.0, 3.0, 12.0)
    rep.kv("f that makes the k0 route exact (effective f)", f_eff, ".4f")
    rep.kv("effective f over nominal f", f_eff / pos["f"], ".4f")
    # f measured with gold itself: bare and under an ideal cover
    rep.line()
    rep.line("f from the cadmium ratio of thin gold on the same spectrum")
    r_cd = cadmium_ratio("Au-197", pos, t_k)
    rep.kv("R_Cd, integral of all energies over integral above 0.5 eV", r_cd, ".4f")
    rep.kv("R_Cd that the Hogdahl formula expects, 1 + f/Q0", 1 + pos["f"] / q_au_lib, ".4f")
    rows = []
    for name, k0x, q1, q2 in (("library", k0_lib, q_au_lib, q_co_lib), ("rebuilt", k0_re, q_au_re, q_co_re)):
        f_cd = (r_cd - 1) * q1
        w = analyse(true_ratio, k0x, f_cd, q1, q2)
        rows.append([name, f_cd, w, (w - 1) * 100])
    rep.table(["data set", "f = (R_Cd - 1) Q0", "w est", "bias %"], rows, ["s", ".4f", ".5f", "+.2f"])
    rep.line()
    # the slope by BOTH routes, each computed here (library Q0)
    w_lo = analyse(true_ratio, c.k0("Co-60"), f_lo, q_au_lib, q_co_lib)
    w_nom = analyse(true_ratio, c.k0("Co-60"), pos["f"], q_au_lib, q_co_lib)
    fd = math.log(w_nom / w_lo) / math.log(pos["f"] / f_lo)
    fn = pos["f"]
    closed = fn / (fn + q_au_lib) - fn / (fn + q_co_lib)
    rep.kv("slope d ln w / d ln f, finite difference (f %g and %g)" % (f_lo, fn), fd, "+.5f")
    rep.kv("slope d ln w / d ln f, closed form (eq-ch31-slope)", closed, "+.5f")
    rep.save("companion/ch31/expected/we_k0.txt")


if __name__ == "__main__":
    main()
