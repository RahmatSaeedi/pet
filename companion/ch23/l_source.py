"""Lesson sec-ch23-d-source: the heat source of each teaching capsule at the
trap centre, middle of the core height. Photons: the chapter's photon Monte
Carlo with the capsule in place (photon_mc.py) plus the capture photons of the
trap water itself; fast neutrons: kerma ratio x water at the trap centre;
reactions inside the body (Lu, Te, Al wall). Then q''' and q' and the total.

    python companion/ch23/l_source.py
"""
import functools
import math

from common import Report, atomic_weight, data, model, prop, save, t23
import l_neutron
import l_photon_mc
from photons import muen

DENSE = {"TeO2": lambda: prop("TeO2", "density"), "MoO3": lambda: prop("MoO3", "density"),
         "Lu2O3": lambda: float(data.reg("ch23.target_props")["Lu2O3"]["density"]),
         "Cu": lambda: prop("Cu", "density")}


@functools.lru_cache(maxsize=None)
def sources() -> dict:
    """Heat source of each capsule (trap centre, middle of the core height)."""
    ph = l_photon_mc.heating()
    ker = {k: v[1] for k, v in l_neutron.kerma_table().items()}
    qn_w, qn_se = l_neutron.trap_water()
    loc = l_neutron.local()
    tg = t23("targets")
    cap = t23("capsule")
    out = {"qn_water": qn_w, "q_gamma": ph, "targets": {}}
    for name in ("TeO2", "MoO3", "Lu2O3", "Cu"):
        g = tg[name]
        rho = DENSE[name]() * float(g["rel_density"])
        r = float(g["radius_cm"])
        length = float(g["mass_g"]) / (rho * math.pi * r * r)
        q_g = ph["targets"][name]
        q_n = ker[name] * qn_w
        q_l = {"Lu2O3": loc["Lu"]["q"], "TeO2": loc["Te"]["q"], "Cu": loc["Cu"]["q"], "MoO3": loc["MoO3"]["q"]}[name]
        q = q_g + q_n + q_l
        try:                                            # photons stay more near the rim (l_mc_rings)
            f_g = l_photon_mc.ring_shape(name)[2]
        except KeyError:
            f_g = 1.0
        f_c = (q_g * f_g + q_n + q_l) / q
        q3 = q * rho                                   # W/cm3
        out["targets"][name] = {"rho": rho, "r": r, "L": length, "q_g": q_g, "q_n": q_n,
                                "q_l": q_l, "q": q, "q3": q3, "f_g": f_g, "f_c": f_c, "q1": q3 * math.pi * r * r,
                                "P": q * float(g["mass_g"]),
                                "mu_r": muen(name, 1.25, "mu") * rho * r}
    rho_al = prop("Al6061", "density")                 # the wall of the capsule
    q_al = ph["wall"] + ker["Al"] * qn_w + loc["Al"]["q"]
    out["wall"] = {"q": q_al, "q3": q_al * rho_al, "t_mm": float(cap["wall_mm"]), "q_g": ph["wall"],
                   "q_n": ker["Al"] * qn_w, "q_l": loc["Al"]["q"]}
    return out


def main() -> None:
    s = sources()
    rep = Report()
    rep.kv("q_n water, trap centre (neutron_mc)", s["qn_water"], ".3f", "W/g")
    rep.line("Heat sources of the teaching capsules (trap centre, midplane)")
    rows = [[n, d["q_g"], d["q_n"], d["q_l"], d["q"]] for n, d in s["targets"].items()]
    w = s["wall"]
    rows.append(["Al wall", w["q_g"], w["q_n"], w["q_l"], w["q"]])
    rep.table(["target", "gamma W/g", "neutron", "local", "total W/g"], rows,
              ["", ".3f", ".4f", ".4f", ".3f"])
    save(rep, "l_source_q")
    rep = Report()
    rep.line("Volumetric and linear rates of the capsules")
    rows = [[n, d["rho"], d["r"], d["L"], d["q3"], d["q1"], d["P"], d["mu_r"]]
            for n, d in s["targets"].items()]
    rep.table(["target", "rho g/cm3", "R cm", "L cm", "q3 W/cm3", "q1 W/cm", "P W", "mu R"],
              rows, ["", ".3f", ".2f", ".3f", ".2f", ".3f", ".3f", ".4f"])
    rep.kv("Al wall: q (all parts)", w["q"], ".3f", "W/g")
    rep.kv("Al wall: q3", w["q3"], ".2f", "W/cm3")
    rep.line("Centre rise over that of a uniform source (photons from l_mc_rings)")
    for n, d in s["targets"].items():
        rep.kv(n, d["f_c"], ".3f")
    save(rep, "l_source")


if __name__ == "__main__":
    main()
