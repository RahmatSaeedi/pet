"""Lesson sec-ch14-c-chain: the heavy-metal chain and the build-up of Pu-239.

Rates per atom are three-group sums at the flux the average fresh element
needs at 10 MW (A-261: ANL BOL shape, amplitude from the fission rate).
Compares the short-time formula N49 = N28 r_c28 t, the constant-flux
formula with burnout and the full chain model (matrix exponential,
constant power). Writes expected/l_chain.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
import lib_cfh as L
from homayoun.report import Report

DAY = model.DAY


def chain_inputs() -> dict:
    cd = c.chain_data()
    shape = c.anl_flux("bol")
    n0 = c.element_n0()
    fe = c.element_fission_rate()
    amp = fe / model.fission_rate(cd, shape, np.array(n0))
    phi = [amp * p for p in shape]
    rc28_parts = [(a - f) * p * model.BARN for a, f, p in
                  zip(cd.sa["U-238"], cd.sf["U-238"], phi)]
    rc28 = sum(rc28_parts)
    ra49 = model.group_rate(cd.sa["Pu-239"], phi)
    rf49 = model.group_rate(cd.sf["Pu-239"], phi)
    ra25 = model.group_rate(cd.sa["U-235"], phi)
    lam29 = cd.lam["U-239"]
    lam39 = cd.lam["Np-239"]
    return dict(cd=cd, shape=shape, n0=n0, fe=fe, amp=amp, phi=phi,
                rc28_parts=rc28_parts, rc28=rc28, ra49=ra49, rf49=rf49,
                ra25=ra25, lam29=lam29, lam39=lam39,
                lag=model.chain_delay_lag(lam29, lam39))


def pu_table(s: dict) -> list[list]:
    """Pu-239 per element (g) at 10, 30 and 50 %: this model, the model with
    the two corrected rates, and the published cell calculations."""
    pub = c.reg14("pu239_published")
    m49, m25, g25 = L.molar("Pu-239"), L.molar("U-235"), c.u235_per_standard()

    def depleted(prod: float, sig: float) -> list[float]:
        cd = c.chain_data()
        sa8, sf8 = cd.sa["U-238"], cd.sf["U-238"]
        cd.sa["U-238"] = [f + prod * (a - f) for a, f in zip(sa8, sf8)]
        for tab in (cd.sa, cd.sf):
            tab["Pu-239"] = [sig * x for x in tab["Pu-239"]]
        _, ns, _ = model.deplete_constant_power(cd, s["shape"], s["n0"], s["fe"],
                                                DAY, 420)
        b = 100 * (1 - ns[:, 0] / ns[0, 0])
        return [float(np.interp(x, b, ns[:, 5])) * m49 / c.NA
                for x in pub["burnup_pct"]]

    anl = [g25 * d / pub["anl_u235_fresh"] * m49 / m25 for d in pub["anl_density"]]
    eir = [g25 * d / pub["eir_u235_fresh"] * m49 / m25 for d in pub["eir_density"]]
    return [[b, *q] for b, *q in zip(pub["burnup_pct"], depleted(1, 1),
                                     depleted(1.25, 1.7), anl, eir)]


def main():
    s = chain_inputs()
    m49 = L.molar("Pu-239")
    n28 = s["n0"][2]
    r = Report()
    r.line("Heavy-metal chain of the average fresh element (10 MW share)")
    r.kv("flux amplitude (x ANL BOL shape)", s["amp"], ".4f")
    r.kv("U-238 atoms N28", n28, ".4e")
    r.kv("U-238 capture rate per atom r_c28", s["rc28"], ".4e", "1/s")
    for g, name in enumerate(("fast", "epithermal", "thermal")):
        r.kv(f"  share of r_c28, {name}",
             s["rc28_parts"][g] / s["rc28"], ".4f")
    r.kv("Pu-239 absorption per atom r_a49", s["ra49"], ".4e", "1/s")
    # fast group of Pu-239 is zero in the chain data; size of that omission
    # with Lamarsh's one-group fast-reactor sigma_a (Table 6.1, tag b)
    sa_fast = float(c.ND["diffusion_data"]["one_group_fast"]["Pu-239"]
                    ["sigma_a"])
    ra49_fast = sa_fast * model.BARN * s["phi"][0]
    r.kv("Pu-239 fast sigma_a (Lamarsh one-group fast)", sa_fast, ".2f", "b")
    r.kv("  omitted fast absorption per atom", ra49_fast, ".4e", "1/s")
    r.kv("  as a share of r_a49", ra49_fast / s["ra49"], ".4f")
    r.kv("Pu-239 fission per atom r_f49", s["rf49"], ".4e", "1/s")
    r.kv("U-235 absorption per atom r_a25", s["ra25"], ".4e", "1/s")
    r.kv("mean life U-239, Np-239",
         f"{1 / s['lam29'] / 60:.2f} min, {1 / s['lam39'] / DAY:.3f} d")
    r.kv("delay U-238 capture -> Pu-239", s["lag"] / DAY, ".3f", "d")
    r.kv("equilibrium N49/N28 = r_c28/r_a49", s["rc28"] / s["ra49"], ".5f")
    r.kv("equilibrium Pu-239 per element",
         n28 * s["rc28"] / s["ra49"] * m49 / c.NA, ".2f", "g")
    r.kv("time scale 1/r_a49", 1 / s["ra49"] / DAY, ".0f", "d")
    r.line()
    ts, ns, _ = model.deplete_constant_power(
        s["cd"], s["shape"], s["n0"], s["fe"], 1.0 * DAY, 160)
    rows = []
    for d in (5, 10, 20, 40, 80, 160):
        t = d * DAY
        short = float(model.pu239_short_time(n28, s["rc28"], t))
        burn = float(model.pu239_constant_flux(n28, s["rc28"], s["ra49"], t))
        full = ns[d, 5] + ns[d, 3] + ns[d, 4]
        rows.append([d, short * m49 / c.NA, burn * m49 / c.NA,
                     ns[d, 5] * m49 / c.NA, full * m49 / c.NA,
                     100 * (1 - ns[d, 0] / ns[0, 0])])
    r.line("Pu-239 per element (g): short-time, constant flux with burnout,")
    r.line("chain model (Pu-239 only; Pu-239 + U-239 + Np-239)")
    r.table(["day", "short", "burnout", "model", "model+pre", "B %"], rows,
            ["d", ".3f", ".3f", ".3f", ".3f", ".2f"])
    r.line()
    r.line("Cross sections behind the two rates (b), flux in 1e13 1/(cm2 s)")
    cd, rows = s["cd"], []
    for g, name in enumerate(("fast", "epithermal", "thermal")):
        rows.append([name, s["phi"][g] / 1e13, cd.sa["U-238"][g] - cd.sf["U-238"][g],
                     cd.sa["Pu-239"][g], cd.sf["Pu-239"][g], cd.sf["U-235"][g]])
    r.table(["group", "flux", "c U-238", "a Pu-239", "f Pu-239", "f U-235"], rows,
            ["", ".2f", ".3f", ".1f", ".1f", ".1f"])
    r.line()
    r.line("Pu-239 per element (g) against published cell calculations")
    r.table(["B %", "model", "1.25 x prod, 1.7 x sigma", "ANL", "EIR"], pu_table(s),
            [".0f", ".2f", ".2f", ".2f", ".2f"])
    r.line("EIR rows at 9.94, 29.29 and 48.36 %; printed masses at 50 % (Table 2-21):")
    r.line("  " + ", ".join(f"{k} {v:.2f}" for k, v in
                            c.reg14("pu239_published")["grams_at_50"].items()))
    r.line("Plutonium atoms and cross section, core at the end of the cycle")
    bal, w = c.anl_balance_eol()["abs"], (8.0, 6 + 4 * c.control_fraction(), 7.0)
    u5 = [c.u235_per_standard() * (1 - q[0] / 100) for q in pu_table(s)]
    mine = s["ra49"] / s["ra25"]
    rows = []
    for name, ws in (("every atom the same flux", w),
                     ("every element the same power", [a / u for a, u in zip(w, u5)])):
        n = [sum(a * q[j] for a, q in zip(ws, pu_table(s)))
             / sum(a * u for a, u in zip(ws, u5)) * L.molar("U-235") / m49
             for j in (1, 3)]
        anl = bal["Pu-239"] / bal["U-235"] / n[1]
        rows.append([name, *n, anl, mine, anl / mine])
    r.table(["weight", "N9/N5 model", "ANL", "a9/a5 ANL", "model", "factor"], rows,
            ["", ".4f", ".4f", ".2f", ".2f", ".2f"])
    r.line("a9/a5: absorptions per atom, Pu-239 over U-235; factor: ANL over model")
    r.kv("equilibrium Pu-239 with both corrections",
         1.25 / 1.7 * n28 * s["rc28"] / s["ra49"] * m49 / c.NA, ".1f", "g")
    r.line()
    r.line("Other chain members in the model at 160 d (g per element)")
    for i, k in enumerate(model.CHAIN):
        if k in ("U-235", "U-238"):
            continue
        r.kv(k, L.grams(ns[160, i], k), ".4g", "g")
    r.save("companion/ch14/expected/l_chain.txt")


if __name__ == "__main__":
    main()
