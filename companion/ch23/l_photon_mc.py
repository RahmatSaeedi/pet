"""Lessons sec-ch23-c-kernel and sec-ch23-c-trap: what the chapter's photon
Monte Carlo (photon_mc.py, kept result data/photon_mc.json) says about the
straight-line kernel, the three-group spectrum and the smeared plates, and the
photon heating of the teaching targets that the rest of the chapter uses.

    python companion/ch23/l_photon_mc.py
"""
import json
import math
import os

import numpy as np

from common import HERE, Report, core_geometry, data, model, photon_at, save, write_csv
from l_capture import budget
from l_core import core_heating, kernel_factors, kernel_heating
import photon_mc as mc
from photons import core_mixture, muen

KEPT = os.path.join(HERE, "data", "photon_mc.json")
TARGETS = ("water", "Al", "Cu", "MoO3", "TeO2", "Lu2O3")


def kept() -> dict:
    return json.load(open(KEPT, encoding="utf-8"))


def mu_en(material: str, e: float) -> float:
    """NIST mu_en/rho; below 0.1 MeV from this program's own cross sections."""
    if e >= 0.1:
        return muen(material, e)
    return _low(material, e)


_MT = None


def _low(material: str, e: float) -> float:
    global _MT
    if _MT is None:
        _MT = {}
        for t, rho in (("TeO2", 1.0), ("MoO3", 1.0), ("Cu", 1.0), ("Lu2O3", 1.0)):
            m = mc.Mats(mc.materials(t, rho))
            _MT[t] = m.dep[mc.PELLET] / m.rho[mc.PELLET]
        m = mc.Mats(mc.materials(None, 1.0))
        _MT["water"] = m.dep[mc.WATER] / m.rho[mc.WATER]
        _MT["Al"] = m.dep[mc.AL] / m.rho[mc.AL]
        mixp = core_mixture()["partial"]
        mm = mc.Mats([("mix", {"H": 0.1119 * mixp["water"], "O": 0.8881 * mixp["water"], "Al": mixp["Al"], "U": mixp["U"]})])
        _MT["mix"] = mm.dep[0] / mm.rho[0]
    return float(np.interp(math.log(e), mc.LEG, _MT[material]))


def photon_power() -> float:
    b = budget()
    return b["photons"] / b["total"] * float(data.reg("hrr.power")) * 1e6


MID = np.sqrt(mc.SPEC_EDGES[:-1] * mc.SPEC_EDGES[1:])


def mid_factor(zt: float) -> float:
    """Mean of the axial cosine over |z| < zt relative to the midplane."""
    a = math.pi * zt / mc.HEXT
    return math.sin(a) / a


def q_from_spectrum(sp: np.ndarray, material: str, rt: float = 0.9, zt: float = 10.0) -> float:
    """W/g at the trap centre, midplane, of a small piece of `material` in the
    tallied photon spectrum (energy track length per unit energy born)."""
    vol = math.pi * rt ** 2 * 2 * zt
    return photon_power() * float(sum(s * mu_en(material, e) for s, e in zip(sp, MID))) / vol / mid_factor(zt)


def with_error(res: dict, name: str, material: str) -> tuple[float, float]:
    q = q_from_spectrum(np.array(res[name]["spectrum"]), material)
    b = [q_from_spectrum(np.array(s), material) for s in res[name]["spectrum_batches"]]
    return q, float(np.std(b, ddof=1) / math.sqrt(len(b)))


def target_heating(res: dict | None = None) -> dict:
    """Photon heating (W/g, midplane) of each teaching target inside its
    capsule and of the aluminium wall: energy left in the body / its mass."""
    res = res or kept()
    p = photon_power()
    out = {}
    for t in ("TeO2", "MoO3", "Lu2O3", "Cu"):
        r = res["capsule_" + t]
        rt, ri, ro = r["case"]["radii"]
        zt = r["case"]["tally"][1]
        m_t = math.pi * rt ** 2 * 2 * zt * r["case"]["rho"]
        m_w = math.pi * (ro ** 2 - ri ** 2) * 2 * zt * 2.70
        f = p / mid_factor(zt)
        out[t] = {"q": r["deposit"][mc.PELLET] * f / m_t, "se": r["deposit_se"][mc.PELLET] * f / m_t,
                  "wall": r["deposit"][mc.WALL] * f / m_w, "wall_se": r["deposit_se"][mc.WALL] * f / m_w}
    return out


def _factor(s: np.ndarray) -> float:
    """Centre rise of a source with ring values s over that of a uniform one:
    ring i (area fractions x0..x1) gives int Q(x)/x dx with Q the heat inside."""
    n = len(s)
    s = s / s.mean()
    total, acc = 0.0, 0.0
    for i, v in enumerate(s):
        x0, x1 = i / n, (i + 1) / n
        total += v * (x1 - x0) + ((acc - v * x0) * math.log(x1 / x0) if i else 0.0)
        acc += v / n
    return total


def ring_shape(t: str, res: dict | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    """Photon energy per ring of the pellet relative to the mean, its standard
    error, and the factor on the centre rise (constant conductivity)."""
    r = (res or kept())["capsule_" + t]
    s, se = np.array(r["rings"]), np.array(r["rings_se"])
    return s / s.mean(), se / s.mean(), _factor(s)


def centre_factor_error(t: str, res: dict | None = None) -> float:
    r = (res or kept())["capsule_" + t]
    s, se = np.array(r["rings"]), np.array(r["rings_se"])
    rng = np.random.default_rng(23)
    return float(np.std([_factor(s + se * rng.standard_normal(len(s))) for _ in range(400)]))


def trap_capture_power() -> dict:
    """Photon power (W) of the H-1 captures in the trap water: Sigma_a x trap
    mean of the thermal flux (DS-II of Chapter 18) x volume x 2.2246 MeV."""
    from l_neutron import phi_th_trap
    from common import s_n
    sig = float(data.nuclear()["neutron_xs"]["nuclides"]["H-1"]["sigma_g"]["value"])
    n_h = 2 * core_mixture()["rho_w"] / 18.015 * float(data.constant("NA_per_mol"))
    s = n_h * sig * 1e-24
    rate = s * phi_th_trap()                                         # per cm3 and second
    q3 = rate * s_n("H-1") * model.MEV_J
    v = mc.PX * mc.PY * mc.H
    return {"sigma": s, "rate": rate, "q3": q3, "P": q3 * v, "V": v}


def heating() -> dict:
    """The photon heating the rest of the chapter uses: capsule Monte Carlo,
    increased by the share of the photons born in the trap water itself."""
    res = kept()
    t = target_heating(res)
    out = {"targets": {}, "thin": {}, "se": {}}
    p_h = trap_capture_power()["P"] / photon_power()
    add = {m: q_from_spectrum(np.array(res["trap_h"]["spectrum"]), m) * p_h for m in TARGETS}
    main_ = {m: q_from_spectrum(np.array(res["plates"]["spectrum"]), m) for m in TARGETS}
    for m in TARGETS:
        out["thin"][m] = main_[m] + add[m]
    for n, d in t.items():
        out["targets"][n] = d["q"] * (1 + add[n] / main_[n])
        out["se"][n] = d["se"]
    out["wall"] = t["TeO2"]["wall"] * (1 + add["Al"] / main_["Al"])
    out["add"] = add
    out["main"] = main_
    return out


def main() -> None:
    res = kept()
    c = core_heating()
    k = kernel_factors(c)
    rep = Report()
    rep.line("Photon Monte Carlo of the chapter: histories and energy check")
    for n, r in res.items():
        rep.kv(n, f"{r['n']:,}  energy found: {sum(r['deposit']) + r['leak']:.4f}")
    rep.line()
    rep.line("Who absorbs the photon energy (share of what is born in the core)")
    d = res["lattice"]["deposit"]
    rep.kv("endless plates: water, Al, meat", f"{d[0]:.3f}, {d[1]:.3f}, {d[2]:.3f}")
    sp = np.array(res["infinite"]["cell_spectrum"][mc.CELL_S])
    fw = core_mixture()["mass_fractions"]["water"]
    mw = sum(a * mu_en("water", e) for a, e in zip(sp, MID))
    mm = sum(a * mu_en("mix", e) for a, e in zip(sp, MID))
    rep.kv("smeared mixture: water", fw * mw / mm, ".3f")
    save(rep, "l_mc_cell")
    rep = Report()
    rep.line("Water at the centre, uniform smeared core, midplane")
    for n, key, lab in (("cylinder0", "core_centre", "no hole"), ("cylinder", "hole_flat", "with the hole")):
        a, s = with_error(res, n, "water")
        b = kernel_heating(c, k, key)["water"]
        rep.line(lab)
        rep.kv("  Monte Carlo", f"{a:.3f} +- {s:.3f}", "", "W/g")
        rep.kv("  straight-line kernel, three groups", b, ".3f", "W/g")
        rep.kv("  kernel / Monte Carlo", b / a, ".3f")
    a0, a1 = (with_error(res, n, "water")[0] for n in ("cylinder0", "cylinder"))
    b0, b1 = (kernel_heating(c, k, n)["water"] for n in ("core_centre", "hole_flat"))
    rep.kv("hole / no hole: Monte Carlo, kernel", f"{a1 / a0:.3f}, {b1 / b0:.3f}")
    q_inf = c["q_mix"] / c["axial"]
    sp = np.array(res["infinite"]["cell_spectrum"][mc.CELL_S])
    w_mc = q_inf * (sum(a * mu_en("water", e) for a, e in zip(sp, MID))
                    / sum(a * mu_en("mix", e) for a, e in zip(sp, MID)))
    w_3 = c["per"]["water"] / c["axial"]
    w_pl = q_inf * res["lattice"]["deposit"][0] / core_mixture()["mass_fractions"]["water"]
    rep.line("endless medium, water, midplane")
    rep.kv("  three groups", w_3, ".3f", "W/g")
    rep.kv("  calculated spectrum, smeared", w_mc, ".3f", "W/g")
    rep.kv("  plates drawn one by one", w_pl, ".3f", "W/g")
    rep.kv("finite / endless, no hole: Monte Carlo, kernel", f"{a0 / w_mc:.3f}, {b0 / w_3:.3f}")
    save(rep, "l_mc_test")
    h = heating()
    rep = Report()
    rep.line("Trap centre, midplane, small pieces in the trap water (W/g)")
    rows = []
    kq = kernel_heating(c, k)
    wm = h["thin"]["water"]
    for m in TARGETS:
        a, sa = with_error(res, "plates", m)
        s, _ = with_error(res, "smeared", m)
        rows.append([m, kq[m], s, a, sa, h["add"][m], h["thin"][m], h["thin"][m] / wm])
    rep.table(["material", "kernel", "smeared", "plates", "se", "trap H", "sum", "/ water"], rows,
              [""] + [".3f"] * 7)
    t = trap_capture_power()
    rep.kv("H-1 captures in the trap water", t["rate"], ".3e", "1/(cm3 s)")
    rep.kv("their photon power, mean", t["q3"], ".3f", "W/cm3")
    sp = np.array(res["plates"]["spectrum"])
    for lo, hi in ((0.03, 0.2), (0.2, 0.8), (0.8, 2.0), (2.0, 10.5)):
        m = (MID >= lo) & (MID < hi)
        rep.kv(f"energy flux share {lo:g}-{hi:g} MeV", sp[m].sum() / sp.sum(), ".3f")
    for t_ in ("water", "Al", "TeO2", "Lu2O3"):
        y = np.array([s * mu_en(t_, e) for s, e in zip(sp, MID)])
        rep.kv(f"heating of {t_} by photons below 0.2 MeV", y[MID < 0.2].sum() / y.sum(), ".3f")
    save(rep, "l_mc_trap")
    rep = Report()
    t = target_heating(res)
    rep.line("Photon heating inside the capsules (Monte Carlo, midplane)")
    rep.table(["target", "in capsule", "se", "thin piece", "ratio", "wall W/g", "se", "with trap H"],
              [[n, d["q"], d["se"], h["main"][n], d["q"] / h["main"][n], d["wall"], d["wall_se"], h["targets"][n]]
               for n, d in t.items()], [""] + [".3f"] * 7)
    save(rep, "l_mc_targets")
    rep = Report()
    rep.line("Where in the pellet the photon energy stays (10 rings of equal area)")
    rep.line("value 1 = uniform")
    for n in ("TeO2", "MoO3"):
        s, se, f = ring_shape(n, res)
        rep.line(n + ": " + " ".join(f"{v:.2f}" for v in s))
        rep.line("  se: " + " ".join(f"{v:.2f}" for v in se))
        rep.kv("centre rise / that of a uniform source", f, ".3f")
        rep.kv("  standard error", centre_factor_error(n, res), ".3f")
    save(rep, "l_mc_rings")
    s, _, _ = ring_shape("TeO2", res)
    write_csv("rings", ["x0", "x1", "v"], [[math.sqrt(i / 10) * 6, math.sqrt((i + 1) / 10) * 6, float(v)]
                                           for i, v in enumerate(s)])
    write_csv("spectrum", ["e", "psi"], [[float(e), float(v)] for e, v in zip(MID, sp / sp.sum() / math.log(mc.SPEC_EDGES[1] / mc.SPEC_EDGES[0]))])


if __name__ == "__main__":
    main()
