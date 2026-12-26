"""Lesson sec-ch18-c-fission: fission-chamber sensitivity, count rates at
two fluxes, coating burnup, and the energy behind a pulse
(eq-ch18-fc-sens, eq-ch18-fc-burn).

    python companion/ch18/l_fission.py
"""
import math

from common import (E_C, NA, YEAR_S, Report, data, mass_u, model, save,
                    sigma_a, sigma_f235, t18)


def main() -> None:
    rep = Report()
    fc = t18("fission_chamber")
    m_g = fc["u235_mass_mg"] * 1e-3
    molar = mass_u("U-235")                # AME2020 atomic mass, u
    n235 = m_g / molar * NA
    sf = sigma_f235()
    eps = fc["eps_coating"]
    s = model.fc_sensitivity(m_g, molar, sf, eps, NA)
    rep.line("Fission chamber: U-235 coating of the teaching chamber")
    rep.kv("U-235 mass", fc["u235_mass_mg"], ".2f", "mg")
    rep.kv("U-235 nuclei N235", n235, ".4e")
    rep.kv("sigma_f (2200 m/s)", sf, ".1f", "b")
    rep.kv("fissions per unit flux N sigma_f", n235 * sf * 1e-24, ".4e", "1/s per nv")
    rep.kv("eps_c (fragment reaches gas)", eps, ".2f")
    rep.kv("sensitivity s = N sigma_f eps_c", s, ".4e", "cps per nv")
    rep.line()
    ps = t18("power_span")
    rows = []
    for name, phi in (("source level", ps["phi_source_level"]),
                      ("1 W level (1e-7 of full)", ps["phi_full_power"] * 1e-7),
                      ("full power, ex-core", fc["phi_excore_full_power"]),
                      ("in-core position", fc["phi_incore"])):
        rows.append([name, phi, s * phi])
    rep.table(["where", "phi nv", "count rate cps"], rows, ["s", ".3g", ".4g"])
    rep.line()
    # coating burnup: total absorption (fission + capture)
    sa = sigma_a("U-235")
    rep.line("Coating burnup N/N0 = exp(-sigma_a phi t), sigma_a = %.1f b" % sa)
    rows = []
    for name, phi in (("ex-core 1e10", fc["phi_excore_full_power"]),
                      ("in-core 1e14", fc["phi_incore"])):
        one_year = model.coating_remaining(sa, phi, YEAR_S)
        t1 = -math.log(0.99) / (sa * 1e-24 * phi) / 86400.0
        rows.append([name, one_year, 1 - one_year, t1])
    rep.table(["flux", "N/N0 1 a", "lost 1 a", "days to -1 %"], rows,
              ["s", ".5f", ".4g", ".4g"])
    rep.line()
    # energy behind the teaching pulse charges (argon W)
    w_ar = float(data.nuclear()["detector_gas"]["W_alpha_eV"]["Ar"]["value"])
    rows = []
    for name, q in (("fission pulse", fc["pulse_charge_fC_fission"]),
                    ("gamma pulse", fc["pulse_charge_fC_gamma"])):
        pairs = q * 1e-15 / E_C
        rows.append([name, q, pairs, pairs * w_ar / 1e3])
    rep.line("Energy deposited in argon behind the teaching pulse charges")
    rep.table(["pulse", "q fC", "ion pairs", "E keV"], rows, ["s", ".2f", ".4g", ".4g"])
    rep.kv("charge ratio fission/gamma", fc["pulse_charge_fC_fission"]
           / fc["pulse_charge_fC_gamma"], ".0f")
    save(rep, "l_fission")


if __name__ == "__main__":
    main()
