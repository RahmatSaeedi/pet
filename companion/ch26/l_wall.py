"""Lesson sec-ch26-i-neutronics: what the aluminium wall of the teaching capsules (Chapter 23:
gap 0.05 mm, wall 1 mm, the SAME wall around every target radius) takes from the neutrons,
against the target inside it, and what it takes from the captures of the target: first
crossing and all crossings (a neutron of the water comes back). Not a capsule design.

    python companion/ch26/l_wall.py
"""
from __future__ import annotations

import math

import numpy as np

import l_capacity as cap
import l_resonance as res
from common import BARN, NA, Report, atomic_weight, data, lu_pellet_xs, model, return_number, save, sigma, spectrum, t26, water_two_group


def walls() -> dict:
    c = data.reg("ch23.capsule")
    gap, t = float(c["gap_mm"]) / 10.0, float(c["wall_mm"]) / 10.0
    n = 2.70 * NA / atomic_weight("Al")
    sa, ss = n * sigma("Al-27", "sigma_a") * BARN, n * sigma("Al-27", "sigma_s_bound") * BARN
    tau = sa * t
    out = dict(t=t, gap=gap, sa=sa, ss=ss, tau=tau, straight=1 - math.exp(-tau), p_c=float(model.p_slab(tau)),
               g=float(model.p_slab(tau)) / (2 * tau), scat=1 - math.exp(-ss * t))
    for k in ("Lu", "Cu", "Te"):
        tg = cap.target(k)
        ri = tg["r"] + gap
        area = math.pi * ((ri + t) ** 2 - ri ** 2)
        g = model.g_from_xs("cyl", tg["r"], tg["sa"], tg["ss"])
        # absorption per unit length and unit incident flux, 2200 m/s
        w, b = sa * area * out["g"], tg["sa"] * math.pi * tg["r"] ** 2 * g
        out[k] = dict(r=tg["r"], ro=ri + t, area=area, wall=w, target=b, ratio=w / b, sa=tg["sa"], g=g)
    te130 = cap.target("Te")
    n_te = te130["sa"] / (cap.element_xs("Te", "sigma_a") + 2 * cap.element_xs("O", "sigma_a")) / BARN
    s130 = 0.3408 * sigma("Te-130", "sigma_g")            # b per Te atom from Te-130 alone
    out["te130"] = dict(sa=n_te * s130 * BARN, ratio=out["Te"]["wall"] / (n_te * s130 * BARN * math.pi * te130["r"] ** 2),
                        times=te130["sa"] / (n_te * s130 * BARN))
    # lutetium with its real cross section in the trap spectrum (it is not 1/v)
    lx = lu_pellet_xs(cap.basis("Lu", "theta_Lu176"))
    q = res.body_rates(dict(nuc="Lu-176", shape="cyl", size=out["Lu"]["r"], n=lx["n176"], bg_a0=lx["bg_a0"], bg_s=lx["bg_s"]),
                       "trap", cap.CACHE)
    e = cap.CACHE["Lu-176"][0]
    inv_v = float(np.trapezoid(res.flux(e, "trap") * np.sqrt(model.E_2200 / e), e)) * BARN     # rate of a 1/v atom of 1 b
    real = lx["n176"] * (q["th_shd"] + q["ep_shd"]) / inv_v * BARN * math.pi * out["Lu"]["r"] ** 2
    m = e < res.E_CD
    th = float(np.trapezoid(res.flux(e, "trap")[m], e[m])) * BARN                       # rate of a constant 1 b, thermal part
    out["lu_real"] = dict(target=real, ratio=out["Lu"]["wall"] / real, mean=q["th_thin"] / th / sigma("Lu-176", "sigma_g"))
    return out


def crossings(o: dict, n: int = 200000) -> dict:
    """Loss of target captures by the wall, reversed Monte Carlo with weights (model.mc_wall)."""
    w = water_two_group()
    rng = np.random.default_rng(int(t26("puzzle")["seed"]))
    out = {}
    for k in ("Lu", "Cu", "Te"):
        q = o[k]
        sa = q["sa"] * (o["lu_real"]["mean"] if k == "Lu" else 1.0)
        out[k] = model.mc_wall(q["r"], q["r"] + o["gap"], q["ro"], sa, o["sa"], w["D2"], w["Sa2"], n, rng)
        p_w = 2.0 * o["sa"] * q["area"] / (math.pi * q["ro"])        # P of the wall alone, thin: Sigma_a 4V/S
        out[k]["hand"] = out[k]["first"] + p_w * return_number(q["ro"])
    return out


def main() -> None:
    o = walls()
    rep = Report()
    rep.line("Aluminium wall of the teaching capsules (Chapter 23), 2200 m/s")
    for k, lab, f, u in (("sa", "Sigma_a", ".5f", "1/cm"), ("ss", "Sigma_s", ".5f", "1/cm"), ("tau", "tau = Sigma_a t", ".4e", ""),
                         ("straight", "absorbed, straight crossing", ".4e", ""), ("p_c", "absorbed, cosine law 1 - 2 E3", ".4e", ""),
                         ("g", "G of the wall", ".4f", ""), ("scat", "scattered, straight crossing", ".4e", "")):
        rep.kv(lab, o[k], f, u)
    rep.line()
    rep.table(["target", "R cm", "outer cm", "wall area", "wall", "target", "wall/target %"],
              [[k, o[k]["r"], o[k]["ro"], o[k]["area"], o[k]["wall"], o[k]["target"], 100 * o[k]["ratio"]] for k in ("Lu", "Cu", "Te")],
              ["", ".3f", ".3f", ".4f", ".3e", ".3e", ".1f"])
    rep.line("wall, target: absorption per cm of length and unit incident flux (cm)")
    rep.kv("Lu with its real cross section, wall/target", 100 * o["lu_real"]["ratio"], ".2f", "%")
    rep.kv("  Lu-176: flux mean of sigma (below 0.5 eV) / sigma at 2200 m/s", o["lu_real"]["mean"], ".3f")
    rep.line()
    c = crossings(o)
    rep.line("Loss of the target captures by the absorption of the wall, percent")
    rep.table(["target", "first crossing", "all crossings", "hand"],
              [[k, 100 * c[k]["first"], 100 * c[k]["all"], 100 * c[k]["hand"]] for k in ("Lu", "Cu", "Te")], ["", ".2f", ".2f", ".2f"])
    rep.line("Monte Carlo of the reversed problem, 200000 histories, long cylinder in water,")
    rep.line("scattering in the wall left out; hand: first crossing + P r of the wall")
    rep.line()
    rep.line("TeO2 if only Te-130 were counted (a bound that is not a value):")
    rep.kv("Sigma_a from Te-130 alone", o["te130"]["sa"], ".3e", "1/cm")
    rep.kv("the real Sigma_a over it", o["te130"]["times"], ".1f")
    rep.kv("wall/target from it", o["te130"]["ratio"], ".2f")
    save(rep, "l_wall")


if __name__ == "__main__":
    main()
