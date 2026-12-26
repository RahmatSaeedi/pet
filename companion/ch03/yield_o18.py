"""Lesson f-excitation: thick-target yield of O-18(p,n)F-18 in enriched
water, 18 -> 3 MeV, from TENDL-2019 cross sections (teaching only) and the
NIST PSTAR stopping power of water; saturation activity per microampere.
The same integral with the IAEA recommended table (TECDOC-1211, 2001),
which is fitted to measurements, shows what the model table costs.
Also: how much a constant stopping power biases a ratio of two channels at
different energies (Ni-64 window 12 -> 9 MeV, copper PSTAR as stand-in).

Output: expected/yield_o18.txt
"""
from __future__ import annotations

import common  # noqa: F401
from common import data, model, Report, R

NA = 6.02214076e23
MB = 1.0e-27                     # cm2 per mb
E_CHARGE = 1.602176634e-19       # C
RX = R("O-18", "p", ["n"], "F-18")


# [start: solve]
def thick_yield(e_in: float, e_out: float, theta: float,
                table=model.xs_table) -> float:
    """F-18 nuclei made per proton: (N_A theta / M_H2O) * integral of
    sigma/(S/rho) dE; S/rho of normal water (same 10 electrons per
    molecule, so the molar mass of normal water is the right one).
    table: model.xs_table (TENDL-2019) or model.xs_recommended (IAEA)."""
    aw = data.nuclear()["atomic_weight"]
    m_h2o = 2 * aw["H"]["value"] + aw["O"]["value"]          # g/mol
    e, s = table("O-18(p,n)F-18")
    e, s = model.with_threshold(e, s, model.reaction_threshold(RX))
    es, ss = model.stopping("water")
    integral = model.yield_integral(e, s, es, ss, e_out, e_in) * MB
    return NA * theta / m_h2o * integral
# [end: solve]


def main() -> None:
    theta = data.reg("targets_ch03.o18_enrichment")
    r = Report()
    r.line("Thick-target yield of O-18(p,n)F-18, water, 18 -> 3 MeV")
    r.line("sigma: TENDL-2019 (teaching only); S/rho: NIST PSTAR (water)")
    r.line()
    e, s = model.xs_table("O-18(p,n)F-18")
    es, ss = model.stopping("water")
    rows = []
    for k in range(3, 19):
        sg = model.interp(float(k), e, s)
        st = model.interp(float(k), es, ss)
        rows.append([k, sg, st, sg / st])
    r.table(["E MeV", "sigma mb", "S/rho MeV cm2/g", "sigma/S"], rows,
            [".0f", ".1f", ".2f", ".3f"])
    trap = sum(0.5 * (a[3] + b[3]) for a, b in zip(rows[:-1], rows[1:]))
    r.line()
    r.kv("integral, 1 MeV trapezoid", trap, ".2f", "mb g/cm2")
    aw = data.nuclear()["atomic_weight"]
    m_h2o = 2 * aw["H"]["value"] + aw["O"]["value"]
    r.kv("molar mass of water", m_h2o, ".3f", "g/mol")
    r.kv("O-18 atom fraction (teaching value)", theta, ".2f")
    y = thick_yield(18.0, 3.0, theta)
    y_hand = NA * theta / m_h2o * trap * MB
    r.kv("Y per proton, 1 MeV trapezoid", y_hand, ".4e")
    r.kv("Y per proton, fine grid (0.01 MeV)", y, ".4e")
    per_ua = 1.0e-6 / E_CHARGE
    r.kv("protons per second in 1 microampere", per_ua, ".4e")
    r.kv("saturation activity per microampere", y * per_ua / 1e9, ".2f",
         "GBq")
    r.line()
    rec = model.xs_recommended
    yr = thick_yield(18.0, 3.0, theta, rec)
    r.line("The same integral, IAEA recommended table (TECDOC-1211, 2001)")
    r.kv("highest value of the table", max(rec("O-18(p,n)F-18")[1]), ".0f",
         "mb")
    r.kv("Y per proton", yr, ".4e")
    r.kv("protons per F-18", 1 / yr, ".0f")
    r.kv("saturation activity per microampere", yr * per_ua / 1e9, ".2f",
         "GBq")
    r.kv("model table / recommended table", y / yr, ".3f")
    for e0 in (18.0, 19.0):
        r.kv(f"pure O-18 water, {e0:.0f} -> 3 MeV",
             thick_yield(e0, 3.0, 1.0, rec) * per_ua / 1e9, ".2f", "GBq/uA")
    for lo, hi in ((3.0, 3.5), (3.5, 11.0), (11.0, 18.0)):
        r.kv(f"share made between {hi:g} and {lo:g} MeV",
             thick_yield(hi, lo, theta, rec) / yr, ".3f")
    r.line()
    # beam loss by nuclear reactions over the proton range (lesson f-xs)
    sp = data.nuclear()["stopping_power"]
    rng = model.interp(18.0, [float(x) for x in sp["E_MeV"]],
                       [float(x) for x in sp["water"]["csda"]])
    n_mol = NA / m_h2o                        # molecules per g
    rad = data.reg("nuclear_models.r0_charge_fm") * (1 + 18 ** (1 / 3))
    sig_geo = 3.141592653589793 * rad ** 2 / 100.0      # fm2 -> b
    r.line("Beam loss by nuclear reactions in water, 18 MeV protons")
    r.kv("CSDA range at 18 MeV (PSTAR)", rng, ".4f", "g/cm2")
    r.kv("water molecules per gram", n_mol, ".4e")
    r.kv("geometric sigma, p + O-18", sig_geo, ".2f", "b")
    for label, sig in (("geometric", sig_geo), ("1 b (upper)", 1.0)):
        ell = 1.0 / (n_mol * sig * 1e-24)              # g/cm2
        r.kv(f"mean free path, {label}", ell, ".1f", "g/cm2")
        r.kv(f"fraction lost in range, {label}", rng / ell * 100, ".2f",
             "%")
    r.line()
    r.line("PSTAR stopping power S/rho (MeV cm2/g) at a few energies")
    rows = []
    for k in (3.0, 6.0, 9.0, 12.0, 18.0):
        rows.append([k, model.interp(k, es, ss),
                     model.interp(k, *model.stopping("copper"))])
    r.table(["E MeV", "water", "copper"], rows, [".0f", ".2f", ".2f"])
    r.line()
    # bias of a channel ratio when S is taken constant (Ni-64, 12 -> 9 MeV)
    rx64 = R("Ni-64", "p", ["n"], "Cu-64")
    rx63 = R("Ni-64", "p", ["n", "n"], "Cu-63")
    ec, sc = model.stopping("copper")
    out = []
    for key, rx in (("Ni-64(p,n)Cu-64", rx64), ("Ni-64(p,2n)Cu-63", rx63)):
        xe, xs = model.xs_table(key)
        xe, xs = model.with_threshold(xe, xs, model.reaction_threshold(rx))
        flat = model.integral_xs(9.0, 12.0, xe, xs)
        wtd = model.yield_integral(xe, xs, ec, sc, 9.0, 12.0)
        out.append((flat, wtd))
    r.line("Ni-64, 12 -> 9 MeV: (p,2n)/(p,n) with S constant and with")
    r.line("S(E) of copper (PSTAR; no nickel table)")
    rc = out[1][0] / out[0][0]
    rw = out[1][1] / out[0][1]
    r.kv("ratio, S constant", rc, ".4f")
    r.kv("ratio, S(E) of copper", rw, ".4f")
    r.kv("relative change", (rw / rc - 1) * 100, "+.1f", "%")
    r.kv("S(9 MeV)/S(12 MeV), copper",
         model.interp(9.0, ec, sc) / model.interp(12.0, ec, sc), ".3f")
    r.line()
    r.line("Nickel layer that slows protons from 12 to 9 MeV, integral of")
    r.line("dE/(S/rho) with the copper table, density of nickel 8.90 g/cm3")
    n = 300
    h = 3.0 / n
    area = sum(h / model.interp(9.0 + (k + 0.5) * h, ec, sc) for k in range(n))
    dens = data.nuclear()["stopping_power29"]["elements"]["Ni"]["density"]
    r.kv("areal density", area * 1000, ".1f", "mg/cm2")
    r.kv("thickness", area / dens * 1e4, ".0f", "micrometre")
    r.kv("shortcut, 3 MeV over the mean of two slopes",
         3.0 / (0.5 * (model.interp(9.0, ec, sc)
                       + model.interp(12.0, ec, sc))) / dens * 1e4, ".0f",
         "micrometre")
    r.save("companion/ch03/expected/yield_o18.txt")


if __name__ == "__main__":
    main()
