"""Lessons sec-ch23-c-core and sec-ch23-c-trap: gamma heating from the
energy balance of an infinite uniform core mixture (eq-ch23-equilibrium),
material shares, the benchmark f_d check, and the geometry factor G of the straight-
line kernel at the trap centre (eq-ch23-G, A-443) with Chapter 15's power map.

    python companion/ch23/l_core.py
"""
import os

import numpy as np

from common import HERE, Report, core_geometry, data, model, save, t23, write_csv
from l_capture import budget
from photons import core_mixture, muen, spectrum

TARGETS = ("water", "Al", "Cu", "MoO3", "TeO2", "Lu2O3")


def core_heating() -> dict:
    g = core_geometry()
    mix = core_mixture()
    b = budget()
    p = float(data.reg("hrr.power")) * 1e6
    pd = p / g["volume"]
    s_ph = b["photons"] / b["total"]
    src = s_ph * pd
    es, ws = spectrum()
    q_mix = model.equilibrium_heating(src, mix["rho"])
    flux = data.reg("hrr_anl.flux_leu_bol")
    ax = float(flux[5]) / float(flux[6])            # trap centre axial avg / midplane
    per = {m: sum(w * q_mix * muen(m, e) / muen("mix", e) for e, w in zip(es, ws))
           for m in TARGETS}
    return {"geom": g, "mix": mix, "pd": pd, "s_ph": s_ph, "src": src, "q_mix": q_mix,
            "axial": ax, "per": per, "es": es, "ws": ws}


def fission_map() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Chapter 15's fission rate per mesh cell (kept by photon_mc.py): cell
    edges in x and y (cm, trap centre at 0) and shares that add to 1."""
    z = np.load(os.path.join(HERE, "data", "fission_map.npz"))
    return z["xe"], z["ye"], z["q"]


def map_factor(mu_in: float, mu_out: float, hh: float, h_ext: float, volume: float,
               n_th: int = 200) -> float:
    """eq-ch23-G on the real map: the sum over all cells of Chapter 15's map of
    the line kernel at the trap centre (midplane). Straight paths through the
    water of the trap (mu_in, half sides of A-443) and the smeared fuel
    (mu_out); relative to an infinite medium with the core-average source."""
    xe, ye, q = fission_map()
    x, y = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    xx, yy = np.meshgrid(x, y)
    k = q > 0
    xx, yy, w = np.abs(xx[k]), np.abs(yy[k]), q[k]
    rho = np.hypot(xx, yy)
    hy, hx = (float(v) for v in t23("kernel")["trap_half_widths_cm"])
    inside = np.minimum(1.0, np.minimum(hx / np.maximum(xx, 1e-9), hy / np.maximum(yy, 1e-9)))
    mu = mu_in * inside + mu_out * (1 - inside)
    tmax = np.arctan(hh / rho)
    u = np.linspace(0, 1, n_th + 1)
    th = tmax[:, None] * u
    zbar = model.chopped_cosine_average(2 * hh, h_ext)
    f = (np.exp(-(mu * rho)[:, None] / np.cos(th)) * np.cos(np.pi * rho[:, None] * np.tan(th) / h_ext) / zbar)
    line = 2 * np.trapezoid(f, u, axis=1) * tmax / (4 * np.pi * rho)
    return float(mu_out * volume / (2 * hh) * np.sum(w * line))


def kernel_factors(c: dict) -> dict:
    """Geometry factor of the straight-line kernel at the trap centre, per
    photon group, for three pictures: the uniform core without a hole, the
    uniform core with the hole, and the real map of Chapter 15."""
    k = t23("kernel")
    a_in, r_out = (float(x) for x in k["fuel_annulus_cm"])
    a_eq = float(k["incore_hole_radius_cm"])
    hh = float(k["half_height_cm"][0])
    h_ext = float(data.reg("hrr.active_height")) / 10.0 + 2 * float(data.reg("hrr.axial_reflector_savings_cm"))
    rho_w, rho_m = c["mix"]["rho_w"], c["mix"]["rho"]
    rows = {}
    for e in c["es"]:
        mu_w = rho_w * muen("water", e)
        mu_m = rho_m * muen("mix", e)
        rows[e] = {
            "mu_w": mu_w, "mu_m": mu_m, "inf": 1.0,
            "core_centre": model.hole_factor(mu_m, mu_m, 0.0, r_out, half_height_cm=hh, h_ext_cm=h_ext),
            "hole_flat": model.hole_factor(mu_w, mu_m, a_in, r_out, half_height_cm=hh, h_ext_cm=h_ext),
            "trap_map": map_factor(mu_w, mu_m, hh, h_ext, c["geom"]["volume"]),
            "sphere": model.sphere_hole_factor(mu_w, a_eq),
        }
    return {"rows": rows, "h_ext": h_ext, "a": a_in, "r_out": r_out, "hh": hh, "a_eq": a_eq}


def kernel_heating(c: dict, t: dict, key: str = "trap_map") -> dict:
    """q of the kernel model (three groups), midplane, W/g, for each material."""
    out = {}
    for m in TARGETS:
        out[m] = sum(w * c["q_mix"] * t["rows"][e][key] * muen(m, e) / muen("mix", e)
                     for e, w in zip(c["es"], c["ws"]))
    return out


def main() -> None:
    c = core_heating()
    rep = Report()
    g, mix = c["geom"], c["mix"]
    rep.line("Core-average photon source (benchmark power and geometry)")
    rep.kv("fuel positions x 7.7 x 8.1 x 60 cm", g["n"], "d")
    rep.kv("core volume", g["volume"], ".0f", "cm3")
    rep.kv("average power density", c["pd"], ".2f", "W/cm3")
    rep.kv("photon share s_ph (l_capture)", c["s_ph"], ".4f")
    rep.kv("photon source S", c["src"], ".3f", "W/cm3")
    rep.line()
    rep.line("Core mixture (Ch 8 cell fractions, water at 38 C, benchmark U)")
    for k, v in mix["partial"].items():
        rep.kv(f"partial density {k}", v, ".4f", "g/cm3")
    rep.kv("mixture density", mix["rho"], ".4f", "g/cm3")
    for k, v in mix["mass_fractions"].items():
        rep.kv(f"mass fraction {k}", v, ".4f")
    save(rep, "l_core_source")
    rep = Report()
    rep.line("Infinite uniform mixture (upper bound): q_mix = S/rho")
    rep.kv("q_mix, core average", c["q_mix"], ".3f", "W/g")
    rep.kv("axial average / midplane (ANL trap)", c["axial"], ".4f")
    rep.kv("q_mix, midplane", c["q_mix"] / c["axial"], ".3f", "W/g")
    rows = [[m, c["per"][m], c["per"][m] / c["axial"]] for m in TARGETS]
    rep.table(["material", "q avg W/g", "q midplane W/g"], rows, ["", ".3f", ".3f"])
    # share of the photon energy absorbed by the water of the core
    fw = mix["mass_fractions"]["water"]
    share = sum(w * fw * muen("water", e) / muen("mix", e) for e, w in zip(c["es"], c["ws"]))
    b = budget()
    rep.line()
    rep.line("Check against the benchmark direct-moderator fraction")
    rep.kv("water share of absorbed photons", share, ".4f")
    rep.kv("photon MeV per fission in water", share * b["photons"], ".3f", "MeV")
    er = b["e"]["ER"]
    fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
    nshare = (b["e"]["ENP"] + b["e"]["END"]) / er
    rep.kv("benchmark: (f_d - neutron share) ER", (fd - nshare) * er, ".3f", "MeV")
    rep.kv("fission photons only: S", (b["e"]["EGP"] + b["e"]["EGD"]) / b["total"] * c["pd"], ".3f",
           "W/cm3")
    save(rep, "l_core")
    t = kernel_factors(c)
    rep = Report()
    rep.line("Geometry factor G of the straight-line kernel (midplane, trap centre)")
    rep.kv("extrapolated height H_ext", t["h_ext"], ".1f", "cm")
    rep.kv("fuel ring of the uniform core", f"{t['a']:.2f} - {t['r_out']:.2f}", "", "cm")
    rows = []
    for e in c["es"]:
        r = t["rows"][e]
        rows.append([e, r["mu_w"], r["mu_m"], r["sphere"], r["core_centre"], r["hole_flat"],
                     r["trap_map"]])
    rep.table(["E MeV", "mu_w 1/cm", "mu_mix", "sphere", "no hole", "hole, uniform", "real map"],
              rows, [".2f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    save(rep, "l_trap_g")
    rep = Report()
    qt, qf, qc = (kernel_heating(c, t, k) for k in ("trap_map", "hole_flat", "core_centre"))
    rep.line("Photon heating of the kernel model, midplane (W/g)")
    rows = [[m, c["per"][m] / c["axial"], qc[m], qf[m], qt[m]] for m in TARGETS]
    rep.table(["material", "infinite", "core centre", "hole, uniform", "real map"], rows,
              ["", ".3f", ".3f", ".3f", ".3f"])
    rep.kv("water: core centre / infinite", qc["water"] / (c["per"]["water"] / c["axial"]), ".4f")
    rep.kv("water: trap / core centre", qt["water"] / qc["water"], ".4f")
    rep.kv("water: hole, uniform / core centre", qf["water"] / qc["water"], ".4f")
    save(rep, "l_trap")
    route(c, t, qt)
    a = np.linspace(0.0, 12.0, 49)
    e1 = c["es"][1]
    mu_w = t["rows"][e1]["mu_w"]
    write_csv("trap-kernel", ["a", "sphere", "cyl"],
              [[float(x), model.sphere_hole_factor(mu_w, x),
                model.hole_factor(mu_w, mu_w, float(x), 400.0)] for x in a])


def route(c: dict, t: dict, qt: dict) -> None:
    """The hand routes of lessons c-core and c-trap, step by step: the water
    share of the mixture in each of the three groups (with uranium), the base
    of G (core-average power), and the trap-water capture photons with the
    straight-line kernel beside the Monte Carlo value."""
    from l_photon_mc import trap_capture_power
    rep = Report()
    mf = c["mix"]["mass_fractions"]
    rep.line("Three-group route to the water heating at the midplane")
    rep.kv("mass fractions water, Al, U", f"{mf['water']:.3f}, {mf['Al']:.3f}, {mf['U']:.3f}")
    rows, tot = [], 0.0
    for e, w in zip(c["es"], c["ws"]):
        r = muen("water", e) / muen("mix", e)
        tot += w * r
        rows.append([e, w, muen("water", e), muen("Al", e), muen("U", e), muen("mix", e), r])
    rep.table(["E MeV", "u_g", "water", "Al", "U", "mix", "water/mix"], rows,
              [".2f", ".2f", ".4f", ".4f", ".4f", ".4f", ".3f"])
    rep.kv("sum of u_g x (water/mix)", tot, ".4f")
    q_mid = c["q_mix"] / c["axial"]
    rep.kv("q_mix midplane x that sum", q_mid * tot, ".3f", "W/g")
    rep.line()
    rep.line("Base of G: the infinite medium at the core-AVERAGE power")
    rep.kv("water, infinite, core average", c["per"]["water"], ".3f", "W/g")
    s = 0.0
    for e, w in zip(c["es"], c["ws"]):
        part = w * c["q_mix"] * muen("water", e) / muen("mix", e)
        g = t["rows"][e]["trap_map"]
        s += part * g
        rep.kv(f"group {e:.2f} MeV: share x G", f"{part:.3f} x {g:.3f} = {part * g:.3f}", "", "W/g")
    rep.kv("water at the trap centre (kernel, real map)", s, ".3f", "W/g")
    rep.line()
    rep.line("Capture photons of the trap water itself (2.2246 MeV)")
    tp = trap_capture_power()
    e_h = 2.2246
    mu_h = c["mix"]["rho_w"] * muen("water", e_h)
    out = model.hole_factor(mu_h, mu_h, t["a"], 400.0)
    rep.kv("source, trap mean", tp["q3"], ".3f", "W/cm3")
    rep.kv("mu_en of water at 2.22 MeV", mu_h, ".4f", "1/cm")
    rep.kv("kernel: share kept from sources inside the hole, 1 - G", 1 - out, ".3f")
    rep.kv("kernel: water at the trap centre", tp["q3"] / c["mix"]["rho_w"] * (1 - out), ".3f", "W/g")
    save(rep, "l_core_route")


if __name__ == "__main__":
    main()
