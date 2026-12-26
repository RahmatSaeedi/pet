"""Lesson sec-ch18-e-chain (KEY derivation d1): from the counts of a gold foil
to the reaction rate per nucleus, with the saturation, decay and counting
factors (eq-ch18-nt ... eq-ch18-rate); factor curves for the figure.

    python companion/ch18/l_chain.py
"""
import math

import numpy as np

from common import Report, csv, data, model, molar, save, t18
import foil_record


def main() -> None:
    rep = Report()
    g = t18("gold_foils")
    rec = foil_record.build()
    b = rec.bare
    rho = float(data.reg("materials06.density_Al"))
    vol = math.pi * (g["foil_diameter_cm"] / 2) ** 2 * g["foil_thickness_cm"]
    rep.line("Bare Al-Au foil at the in-core teaching position (synthetic record)")
    rep.kv("foil volume", vol, ".5e", "cm3")
    rep.kv("foil mass (Al density)", rho * vol * 1e3, ".4f", "mg")
    rep.kv("gold mass", b.mass_au_g * 1e6, ".4f", "ug")
    rep.kv("Au molar mass (CIAAW)", molar("Au"), ".5f", "g/mol")
    rep.kv("target nuclei N_t", b.n_t, ".5e")
    rep.kv("Au-198 half-life", data.half_life("Au-198", "d"), ".4f", "d")
    rep.kv("decay constant", rec.lam, ".5e", "1/s")
    fs, fd, fc = model.factors(rec.lam, rec.t_irr, rec.t_d, rec.t_c)
    rep.kv("t_irr, t_d, t_c", f"{rec.t_irr:.0f}, {rec.t_d:.0f}, {rec.t_c:.0f}", "", "s")
    rep.kv("saturation factor F_s", fs, ".5e")
    rep.kv("decay factor F_d", fd, ".6f")
    rep.kv("counting factor F_c", fc, ".6f")
    rep.kv("live time", rec.t_live, ".1f", "s")
    rep.kv("peak efficiency (412 keV)", rec.eps, ".4f")
    rep.kv("I_gamma 411.8 keV", rec.i_g, ".4f")
    rep.line()
    a_inf = b.n_t * b.r_true
    rep.line("Forward: from the true rate to the expected counts")
    rep.kv("true rate per nucleus r", b.r_true, ".4e", "1/s")
    rep.kv("saturation activity N_t r", a_inf, ".4e", "Bq")
    rep.kv("activity at EOB", a_inf * fs, ".4e", "Bq")
    rep.kv("activity at start of count", a_inf * fs * fd, ".4e", "Bq")
    rep.kv("expected net peak counts", b.counts_expected, ".5e")
    rep.line()
    rep.line("Inverse: from the recorded counts back to the rate")
    rep.kv("recorded net peak counts C", b.counts, "d")
    r = model.rate_from_counts(b.counts, b.n_t, rec.lam, rec.t_irr, rec.t_d,
                               rec.t_c, rec.eps, rec.i_g, rec.t_live)
    rep.kv("rate from counts r", r, ".4e", "1/s")
    rep.kv("relative counting uncertainty", 1 / math.sqrt(b.counts), ".2e")
    rep.kv("same, real time used as live time", model.rate_from_counts(
        b.counts, b.n_t, rec.lam, rec.t_irr, rec.t_d, rec.t_c, rec.eps, rec.i_g),
        ".4e", "1/s")
    rep.line()
    rep.line("Factors against time in units of the half-life (x = t / T1/2)")
    rows, crow = [], []
    for x in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 5.0):
        lt = math.log(2) * x
        rows.append([x, 1 - math.exp(-lt), math.exp(-lt), (1 - math.exp(-lt)) / lt,
                     (1 - math.exp(-lt)) / x])
    rep.table(["x", "F_s", "F_d", "F_c", "F_s/x"], rows,
              [".2f", ".4f", ".4f", ".4f", ".4f"])
    for x in np.linspace(0.01, 5.0, 100):
        lt = math.log(2) * x
        crow.append([x, 1 - math.exp(-lt), math.exp(-lt), (1 - math.exp(-lt)) / lt])
    csv("factors", ["x", "Fs", "Fd", "Fc"], crow)
    save(rep, "l_chain")


if __name__ == "__main__":
    main()
