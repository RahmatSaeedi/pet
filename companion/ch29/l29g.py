"""Lessons 22-24: mass of the layer, money of recovery, activation of the
parts. Worked examples 8 (activation) and 10 (Ni-63)."""
from __future__ import annotations

import math

import numpy as np

import l29c as C
import setup29 as s
import t29chan as ch
from setup29 import PRICE, REC, Report, Rg, data, m

OPS = Rg("target29.annual_operation")
RECOVERY = {"Ni": REC["ni_recovery"], "Zn": REC["zn_recovery"],
            "Y": REC["y_recovery"], "O18": REC["o18_recovery"]}
PROC = {"Ni": REC["process_EUR_per_batch"]["ni"],
        "Zn": REC["process_EUR_per_batch"]["zn"],
        "Y": REC["process_EUR_per_batch"]["y"],
        "O18": REC["process_EUR_per_batch"]["o18"]}


def target_mass_mg(el: str, w=None) -> dict:
    """Metal in the beam and on the plate (area margin); the enriched metal
    has the same atoms per cm2 as the natural one, so its mass thickness is
    larger by the ratio of molar masses."""
    ei, eo = w or s.windows()[el]
    f = ch.mass_factor(el, s.THETA[el])
    rt = m.rho_t(ei, eo, el) * f
    b = rt * s.AREA * 1e3
    return {"rt": rt * 1e3, "factor": f, "inbeam": b,
            "plated": b * REC["plating_area_margin"]}


def unit_price_mg(el: str) -> float:
    return {"Ni": PRICE["ni64_EUR_mg"], "Zn": PRICE["zn68_EUR_mg"],
            "Y": PRICE["y89_EUR_g"] / 1e3,
            "O18": PRICE["o18_water_EUR_g"] / 1e3}[el]


def cost_batch(mass_mg: float, price_mg: float, r: float, proc: float) -> dict:
    """No recovery: m p. Recovery of the share r at a cost proc per batch:
    m p (1 - r) + proc. Equal at r* = proc/(m p)."""
    c0 = mass_mg * price_mg
    return {"no_recovery": c0, "with": c0 * (1 - r) + proc, "r_star": proc / c0}


def cost(el: str) -> dict:
    mg = C.VOL * 1e3 if el == "O18" else target_mass_mg(el)["plated"]
    return dict(cost_batch(mg, unit_price_mg(el), RECOVERY[el], PROC[el]),
                mass=mg, r=RECOVERY[el], proc=PROC[el],
                price=unit_price_mg(el))


def o18_cycles() -> dict:
    a, d = 1 - REC["o18_recovery"], REC["o18_contamination_per_cycle"]
    f, n = s.TH_O18, data.abundance("O-18")
    o = {"a": a, "d": d, "steady": (a * f + d * n) / (a + d)}
    th = f
    for k in range(1, 31):
        th = th * (1 - a - d) + a * f + d * n
        if k in (1, 10, 30):
            o[f"after {k}"] = th
    return o


def charge_year() -> float:
    """uA h on the water target in a teaching year."""
    return OPS["runs_per_day"] * OPS["days"] * OPS["run_h"] * OPS["i_f18_uA"]


def activation() -> dict:
    """First Havar foil (TENDL, the cobalt, chromium and nickel channels
    read; iron, tungsten and the rest are not counted) and copper hit by a
    small share of the beam (IAEA, natural copper). Every Ni-57 atom becomes
    Co-57 in days, so it is counted there at once."""
    ab, aw = data.abundance, data.nuclear()["atomic_weight"]
    t = s.foil_mass()
    e1 = m.energy_after(s.E0, t, "copper")
    o = {"E in": s.E0, "E out": e1}
    y = {}
    wt = {"Co": s.HAVAR["co_wt"], "Cr": s.HAVAR["cr_wt"],
          "Ni": s.HAVAR["ni_wt"]}
    for iso, el, key, prod in (
            ("Co-59", "Co", "Co-59(p,x)Co-58", "Co-58"),
            ("Co-59", "Co", "Co-59(p,x)Co-57", "Co-57"),
            ("Ni-58", "Ni", "Ni-58(p,x)Co-57", "Co-57"),
            ("Ni-58", "Ni", "Ni-58(p,x)Ni-57", "Co-57"),
            ("Ni-60", "Ni", "Ni-60(p,x)Co-57", "Co-57"),
            ("Cr-52", "Cr", "Cr-52(p,n)Mn-52", "Mn-52")):
        sig = sum(m.sigma_at(e1 + (s.E0 - e1) * (k + .5) / 20, key)
                  for k in range(20)) / 20
        n = wt[el] * (1 if el == "Co" else ab(iso)) / aw[el]["value"] * m.NA * t
        part = n * sig * m.MB
        y[prod] = y.get(prod, 0.0) + part
        o["sigma " + key] = sig
        o["   Y " + key] = part
    for p, v in y.items():
        o["Y " + p] = v
    iav = charge_year() / (365.25 * 24)
    o["uAh per year"] = charge_year()
    o["mean current uA"] = iav
    for p, v in y.items():
        th = data.half_life(p, "d")
        a1 = v * iav * m.protons_per_uC() / 1e6 * \
            m.M3.saturation_factor(365.25, th)
        o[f"MBq {p} 1 y"] = a1
        o[f"MBq {p} 1 y + 30 d"] = a1 * m.M3.decay_factor(30, th)
        o[f"MBq {p} 1 y + 1 y"] = a1 * m.M3.decay_factor(365.25, th)
    et = s.e_target()
    ycu = m.thick_yield("Cu-nat(p,x)Zn-65", "copper",
                        1.0 / aw["Cu"]["value"], 2.5, et)
    th = data.half_life("Zn-65", "d")
    icol = iav * OPS["collimator_fraction"]
    o.update({"Zn-65 Y": ycu, "Zn-65 MBq/uA sat":
              ycu * m.protons_per_uC() / 1e6, "collimator mean nA": icol * 1e3})
    for yr in (1, 10):
        o[f"Zn-65 MBq {yr} y"] = o["Zn-65 MBq/uA sat"] * icol * \
            m.M3.saturation_factor(365.25 * yr, th)
    return o


def ni63_log(e_out: float, e_in: float) -> float:
    """Integral of sigma/S (mb g/cm2) with the logarithm of the model's
    cross section drawn straight between its points, one per MeV."""
    xs, ys = m.sigma("Ni-64(p,pn)Ni-63")
    p = [(x, math.log(y)) for x, y in zip(xs, ys) if y > 0]
    e, sp = m.grid("Ni")
    sg = np.exp(np.interp(e, [a for a, _ in p], [b for _, b in p],
                          left=-np.inf))
    return m._integral(e, sg / sp, e_out, e_in)


def ni63() -> dict:
    """Ni-63 gathered in nickel that is used again and again. The table is
    the sum of (p,d), open from 7.55 MeV, and (p,pn), from 9.81 MeV."""
    ei, eo = s.windows()["Ni"]
    y = m.thick_yield("Ni-64(p,pn)Ni-63", "Ni", s.THETA["Ni"]["Ni-64"]
                      / ch.atomic_weight("Ni"), eo, ei)
    y12 = m.thick_yield("Ni-64(p,pn)Ni-63", "Ni", s.THETA["Ni"]["Ni-64"]
                        / ch.atomic_weight("Ni"), 9.0, 12.0)
    n_p = s.I_SOLID * m.protons_per_uC() * s.IRR_H["Ni"] * 3600
    mg = target_mass_mg("Ni")["plated"]
    lam = math.log(2) / data.half_life("Ni-63", "s")
    o = {"Y": y, "Y 12->9": y12, "threshold": m.threshold("Ni-64(p,pn)Ni-63"),
         "nuclei per run": y * n_p, "Bq per run": y * n_p * lam,
         "Bq/mg per run": y * n_p * lam / mg,
         "nuclei per run 12->9": y12 * n_p, "Bq per run 12->9": y12 * n_p * lam}
    pre = m.NA * s.THETA["Ni"]["Ni-64"] / ch.atomic_weight("Ni") * m.MB
    for name, a, b in (("rule", eo, ei), ("12->9", 9.0, 12.0)):
        o[f"Bq per run {name}, logarithm"] = \
            ni63_log(a, b) * pre * n_p * lam
    o["threshold (p,pn)"] = m.M3.reaction_threshold(
        m.M3.Reaction("Ni-64", "p", ["p", "n"], "Ni-63"))
    o["threshold (p,d)"] = m.M3.reaction_threshold(
        m.M3.Reaction("Ni-64", "p", ["d"], "Ni-63"))
    for r in (0.90, 0.95):
        o[f"cap r={r}"] = 1 / (1 - r)
        for n in (10, 50):
            o[f"runs in metal r={r} n={n}"] = (1 - r ** n) / (1 - r)
    return o


if __name__ == "__main__":
    r = Report()
    for el in ("Ni", "Zn", "Y"):
        t = target_mass_mg(el)
        k = cost(el)
        r.line(f"{el}: factor {t['factor']:.4f} mg/cm2 {t['rt']:.1f} in beam "
               f"{t['inbeam']:.1f} plated {t['plated']:.1f} mg")
        r.line(f"   no rec {k['no_recovery']:.2f}, with r={k['r']} "
               f"{k['with']:.2f} EUR, r* {k['r_star']:.3f}")
    k = cost("O18")
    r.line(f"O18: {k['mass']:.0f} mg {k['no_recovery']:.1f} {k['with']:.1f} "
           f"r* {k['r_star']:.4f}")
    for a, b in o18_cycles().items():
        r.kv(a, b, ".5f")
    r.save("companion/ch29/expected/l_mass_cost.txt")
    r = Report()
    for a, b in activation().items():
        r.kv(a, b, ".4g")
    r.save("companion/ch29/expected/we8.txt")
    r = Report()
    for a, b in ni63().items():
        r.kv(a, b, ".4g")
    r.save("companion/ch29/expected/we10.txt")
