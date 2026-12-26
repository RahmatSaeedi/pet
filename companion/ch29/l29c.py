"""Lessons 4-7: the water target (yield, heat in the water, heat through the
wall) and the nitrogen target. Worked example 7."""
from __future__ import annotations

import math

import setup29 as s
import thermal as T
from setup29 import Report, data, m

VOL = math.pi * (s.LC["diameter_mm"] / 20) ** 2 * s.LC["length_mm"] / 10  # cm3
A_WALL = (math.pi * s.LC["diameter_mm"] * s.LC["length_mm"]
          + math.pi * s.LC["diameter_mm"] ** 2 / 4) / 100.0     # cm2, no foil
H_BOIL = s.Rg("target29.boiling_target_h")
H_OUT = H_BOIL["h_W_cm2K"]
T_COOL = H_BOIL["t_water_C"]
C_W = 4.18        # J/(g K), Chapter 13's isobar at 30-60 C


def f18_yield(e_in: float, e_out: float = None) -> float:
    return m.thick_yield("O-18(p,n)F-18", "water", s.TH_O18 / s.M_H2O,
                         s.E_LOW_W if e_out is None else e_out, e_in, s.RX_F18)


def n13_yield(e_in: float) -> float:
    """N-13 from the O-16 left in the enriched water: all oxygen that is not
    O-18 taken as O-16 (O-17 neglected)."""
    return m.thick_yield("O-16(p,a)N-13", "water", (1 - s.TH_O18) / s.M_H2O,
                         6.0, e_in, s.RX_N13)


def liquid() -> dict:
    et = s.e_target()
    y = f18_yield(et)
    sat = m.sat_per_uA(y)
    f1 = m.M3.saturation_factor(s.IRR["f18"], s.T_H["F-18"])
    yn = n13_yield(et)
    n_atoms = y * s.I_F18 * m.protons_per_uC() * 3600
    o = {"E water": et, "Y": y, "sat GBq/uA": sat, "sat factor 1 h": f1,
         "EOB/uA": sat * f1, "EOB 50 uA": sat * f1 * s.I_F18,
         "protons per F-18": 1 / y, "I for 31.4 GBq": 31.4 / (sat * f1),
         "I for 45.5 GBq": 45.5 / (sat * f1),
         "share above 6 MeV": f18_yield(et, 6.0) / y,
         "N13 Y": yn, "N13 EOB GBq": m.eob(yn, s.I_F18, 1, s.T_H["N-13"]) / 1e9,
         "F18 nuclei made in 1 h": n_atoms,
         "F18 ug": n_atoms * 18 / m.NA * 1e6, "volume cm3": VOL,
         "stop depth 17.26->3 mm": m.rho_t(et, 3.0, "water") * 10,
         "I at 2 h for the same EOB": 31.4 / (sat * m.M3.saturation_factor(
             2.0, s.T_H["F-18"]))}
    for e in (14, 16, 18):
        o[f"sat {e}"] = m.sat_per_uA(f18_yield(e))
    return o


def heat_water() -> dict:
    et = s.e_target()
    p = m.beam_power(s.I_F18, et)
    j0 = s.FB * s.I_F18 / s.AREA                  # uA/cm2 on the axis
    dT = 100.0 - 30.0
    depth = m.rho_t(et, 1.0, "water") * 10
    o = {"P W": p, "range 17.26 mm": m.csda(et, "water") * 10,
         "E 1 mm before end": None, "axis W/cm3 at entry":
         m.volumetric_power(j0, m.S_at(et, "water"), 1.0),
         "mean W/cm3 in beam cylinder": p / (s.AREA * m.csda(et, "water")),
         "beam cylinder cm3": s.AREA * m.csda(et, "water"),
         "dT/dt all water K/s": p / (VOL * C_W),
         "time to 100 C, all water s": VOL * C_W * dT / p,
         "time to 100 C, cylinder s":
         s.AREA * m.csda(et, "water") * C_W * dT / p,
         "conduction only, 6 mm slab K":
         p / (s.AREA * 1e-4) * 6e-3 / 2 / 0.65, "depth to 1 MeV": depth}
    # energy left 1 mm (0.1 g/cm2) before the end of range
    e = m.grid("water")[0]
    import numpy as np
    rr = np.array([m.csda(float(x), "water") for x in np.arange(2, 18, 0.5)])
    e1 = float(np.interp(0.1, rr, np.arange(2, 18, 0.5)))
    o["E 1 mm before end"] = e1
    o["share of power in last mm"] = e1 / et
    del e
    return o


def wall(i_uA: float = None) -> dict:
    """Boiling, mixed water at one temperature: P = h A (T_w - T_0)."""
    i = s.I_F18 if i_uA is None else i_uA
    p = m.beam_power(i, s.e_target())
    d = p / (H_OUT * A_WALL)
    tw = T_COOL + d
    o = {"P": p, "A cm2": A_WALL, "A/spot": A_WALL / s.AREA,
         "wall flux W/cm2": p / A_WALL, "spot flux W/cm2": p / s.AREA,
         "dT": d, "T water C": tw, "p_sat bar": T.p_sat_bar(tw)}
    for h in H_BOIL["others_h"]:
        o[f"T at h={h}"] = T_COOL + p / (h * A_WALL)
        o[f"p at h={h}"] = T.p_sat_bar(T_COOL + p / (h * A_WALL))
    return o


# ------------------------------------------------------------ nitrogen gas
AW_N = data.nuclear()["atomic_weight"]["N"]["value"]
TH_N = data.abundance("N-14")


def c11_yield(e_in: float, e_out: float) -> float:
    return m.thick_yield("N-14(p,a)C-11", "N2", TH_N / AW_N, max(e_out, 4.0),
                         e_in, s.RX_C11)


def gas() -> dict:
    g = s.GC
    et = s.e_target()
    rho1 = s.Rg("target29.nitrogen_density_1atm")
    rho = g["fill_bar"] / 1.01325 * rho1
    fh = g["t_cold_K"] / g["t_hot_K"]
    rt = rho * g["length_cm"]
    need = m.csda(et, "N2")
    ec = m.energy_after(et, rt, "N2")
    eh = m.energy_after(et, rt * fh, "N2")
    yc, yf = c11_yield(et, ec), c11_yield(et, 4.0)
    yh = c11_yield(et, eh)
    o = {"rho cold g/cm3": rho, "rho_t cold g/cm2": rt, "range g/cm2": need,
         "range at 1 atm m": need / rho1 / 100,
         "bar to stop in 20 cm": need / g["length_cm"] / rho1 * 1.01325,
         "E out cold": ec, "density factor": fh, "E out hot": eh,
         "Y full": yf, "Y cold": yc, "Y hot": yh, "Y hot/full": yh / yf,
         "sat full GBq/uA": m.sat_per_uA(yf), "sat hot": m.sat_per_uA(yh),
         "EOB hot 30 uA 20 min GBq": m.eob(yh, 30, g_irr(), s.T_H["C-11"]) / 1e9,
         "end wall W at 30 uA": 30 * eh, "P closed at 500 K bar":
         g["fill_bar"] / fh, "gas mass g": rho * math.pi *
         (g["diameter_mm"] / 20) ** 2 * g["length_cm"]}
    for t in (293.15, 350, 400, 450, 500, 600):
        e = m.energy_after(et, rt * 293.15 / t, "N2")
        o[f"T={t:g} E_out"] = e
        o[f"T={t:g} Y/full"] = c11_yield(et, e) / yf
    return o


def g_irr() -> float:
    return s.IRR["c11"]


def _save(title: str, d: dict, name: str) -> None:
    r = Report().line(title)
    for k, v in d.items():
        r.kv(k, v, ".5g")
    r.save(f"companion/ch29/expected/{name}.txt")


if __name__ == "__main__":
    _save("Water target, O-18(p,n)F-18, IAEA recommended", liquid(), "l_liquid")
    _save("Heat in the water", heat_water(), "l_liquidheat")
    _save("Heat through the wall", wall(), "l_liquidwall")
    _save("Nitrogen target, N-14(p,a)C-11, IAEA recommended", gas(), "we7")
