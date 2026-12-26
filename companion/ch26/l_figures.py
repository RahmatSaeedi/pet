"""Curves of the figures that no lesson program prints: resonance window of a gold foil, flux
inside a target across the thermal range, f inferred from the cadmium ratio of a foil against
its thickness, and the clock of a pneumatic irradiation.

    python companion/ch26/l_figures.py
"""
from __future__ import annotations

import math

import numpy as np

import l_resonance as res
import l_thermal
from common import BARN, Report, i6, m6, model, save, sigma, t26, write_csv


def g_of(v: dict, sc: float, st: float, e: float) -> float:
    """Mean flux inside the body over the incident flux at one energy."""
    n = v["n"]
    sa = n * sc * BARN + v.get("bg_a0", 0.0) * math.sqrt(model.E_2200 / e)
    ss = n * max(st - sc, 0.0) * BARN + v.get("bg_s", 0.0)
    return model.g_from_xs(v["shape"], v["size"], sa, ss)


def main() -> None:
    bd = l_thermal.bodies()
    au = res.curves("Au-197", upper=1e4)
    lu = res.curves("Lu-176", upper=1e4)
    co = res.curves("Co-59", upper=1e4)

    def at(c, e):
        return float(np.interp(e, c[0], c[1])), float(np.interp(e, c[0], c[2]))
    # (a) the gold resonance
    es = np.unique(np.concatenate([np.linspace(3.0, 4.6, 30), np.linspace(4.6, 5.2, 121), np.linspace(5.2, 7.0, 34)]))
    rows = []
    for e in es:
        sc, st = at(au, e)
        rows.append([float(e), st, g_of(bd["Au foil 25 um"], sc, st, e), g_of(bd["Au foil 100 um"], sc, st, e)])
    write_csv("lump", ["E", "st", "g25", "g100"], rows)
    # (b) thermal range: Maxwellian E phi(E) (peak 1) and G(E) of the cobalt wire and the Lu cylinder
    kt = 8.617333e-5 * res.T_K
    rows = []
    for e in np.geomspace(2e-3, 0.5, 90):
        mx = (e / kt) ** 2 * math.exp(-e / kt) / (4 * math.exp(-2.0))
        rows.append([float(e), mx, g_of(bd["Co wire R 0.5 mm"], *at(co, e), e), g_of(bd["Lu2O3 pellet, 80 % Lu-176"], *at(lu, e), e)])
    write_csv("inside", ["E", "maxwell", "co", "lu"], rows)
    # (c) f from the cadmium ratio of a gold foil, thin-foil relation
    q0 = sigma("Au-197", "I_g") / sigma("Au-197", "sigma_g")
    rows = []
    rep = Report()
    rep.line("f inferred by f = (R_Cd - 1) Q0 from a gold foil, no self-shielding correction")
    cache = {"Au-197": au}
    for t in (0.1, 0.3, 1.0, 2.0, 3.5, 5.0, 10.0, 15.0, 25.0, 40.0, 60.0, 80.0, 100.0):
        r = [t]
        for pos in ("trap", "in-core"):
            q = res.body_rates(dict(nuc="Au-197", shape="slab", size=t * 1e-4, n=bd["Au foil 25 um"]["n"]), pos, cache)
            r.append(m6.f_from_cd_ratio((q["th_shd"] + q["ep_shd"]) / q["ep_shd"], q0))
        r.append(q["ep_shd"] / q["ep_thin"])
        rows.append(r)
    write_csv("rcd", ["t", "trap", "core", "gepi"], rows)
    rep.table(["t um", "f trap", "f core", "G above"], rows, [".1f", ".1f", ".2f", ".4f"])
    save(rep, "l_figures")
    # (d) the clock of one pneumatic irradiation, 60 s
    p = t26("pneumatic")
    ti, to, ramp, tb = p["t_in_s"], p["t_out_s"], p["ramp_fraction"], 60.0
    from homayoun import data
    lam = {k: math.log(2) / (data.half_life(k, "h") * 3600) for k in ("Al-28", "Mn-56")}
    rows = []
    for t in np.unique(np.concatenate([np.linspace(0, ti, 5), np.linspace(ti, ti + tb, 31), np.linspace(ti + tb, 160.0, 46)])):
        r = [float(t)]
        for k in ("Al-28", "Mn-56"):
            la = lam[k]
            a_in = ramp * (1 - math.exp(-la * min(t, ti)))
            a = a_in
            if t > ti:
                tt = min(t - ti, tb)
                a = a_in * math.exp(-la * tt) + 1 - math.exp(-la * tt)
            if t > ti + tb:
                a *= math.exp(-la * (t - ti - tb))
            r.append(100 * a)
        rows.append(r)
    write_csv("clock", ["t", "al", "mn"], rows)


if __name__ == "__main__":
    main()
