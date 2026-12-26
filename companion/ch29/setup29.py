"""Chapter 29 derived inputs shared by the programs (register and data
files; nothing is typed twice)."""
from __future__ import annotations

import math

import c29 as c  # noqa: F401
from c29 import M3, R, Report, Rg, data, m  # noqa: F401

E0 = Rg("target29.e_beam_MeV")
FOIL_UM = Rg("target29.window_pair")["foil_um"]
N_FOIL = Rg("target29.window_pair")["n_foils"]
HAVAR = Rg("target29.havar")
RHO_HAVAR = HAVAR["density"]
I_F18 = Rg("cyclotron28.beam_current_f18_uA")
I_SOLID = Rg("cyclotron28.beam_current_solid_uA")
SPOT_MM = Rg("cyclotron28.spot_diameter_mm")
E_LOW_W = Rg("cyclotron28.o18_exit_MeV")          # 3 MeV
FB = m.gaussian_peak_over_mean(Rg("target29.beam_profile")["spot_radius_sigma"])
TH_O18 = Rg("targets_ch03.o18_enrichment")
M_H2O = m.M28.MATERIALS["water"]["A"]
RX_F18 = R("O-18", "p", ["n"], "F-18")
RX_C11 = R("N-14", "p", ["a"], "C-11")
RX_N13 = R("O-16", "p", ["a"], "N-13")
IRR = Rg("target29.irradiation_h")
RULE = Rg("target29.window_rule")
WAIT = RULE["wait_h"]
LC = Rg("target29.liquid_chamber")
GC = Rg("target29.gas_chamber")
GEO = Rg("target29.solid_geometry")
REC = Rg("target29.recovery")
PRICE = Rg("target29.prices")
K = Rg("target29.k_300K")
TMELT = Rg("target29.melting_K")
RHO_EL = {k: v["density"] for k, v in
          data.nuclear()["stopping_power29"]["elements"].items()}
T_H = {n: data.half_life(n, "h") for n in
       ("F-18", "C-11", "N-13", "Cu-64", "Ga-68", "Zr-89", "Ga-66", "Ga-67",
        "Zr-88", "Cu-61", "Co-61", "Cu-60", "Cu-62", "Co-55")}
PROD = {"Ni": "Cu-64", "Zn": "Ga-68", "Y": "Zr-89"}
IRR_H = {"Ni": IRR["cu64"], "Zn": IRR["ga68"], "Y": IRR["zr89"]}
WAIT_H = {"Ni": WAIT["cu64"], "Zn": WAIT["ga68"], "Y": WAIT["zr89"]}
CH3W = {"Ni": (12.0, 9.0), "Zn": (14.0, 9.0), "Y": (14.0, 9.0)}   # Ch 3, 28
THETA = {"Ni": M3.mixture("Ni-64", Rg("targets_ch03.ni64_enrichment"), m.NI_ISO),
         "Zn": M3.mixture("Zn-68", Rg("targets_ch03.zn68_enrichment"), m.ZN_ISO),
         "Y": {"Y-89": 1.0}}
AREA = math.pi * (SPOT_MM / 10.0) ** 2 / 4.0       # cm2 of the round spot


def foil_mass() -> float:
    """g/cm2 of ONE Havar foil."""
    return RHO_HAVAR * FOIL_UM * 1e-4


def e_target(stand_in: str = "copper") -> float:
    """Energy entering the target behind the Havar pair; the stopping table
    of copper stands in for Havar, as in Chapter 28 (D-291)."""
    return m.energy_after(E0, N_FOIL * foil_mass(), stand_in)


def windows(basis: str = "best", m_max: float | None = None,
            share: float | None = None, rnd: int | None = 1) -> dict:
    """{element: (E_in, E_out)} of the teaching rule."""
    mm = RULE["m_max"] if m_max is None else m_max
    sh = RULE["tail_yield"] if share is None else share
    out = {}
    for el, d in c.CH.items():
        k1, r1, _ = d["main"]
        k2, r2, _ = d["p2n"]
        ei = m.e_in_rule(lambda e: m.sigma_at(e, k2, r2, basis),
                         lambda e: m.sigma_at(e, k1, r1, basis), mm)
        if rnd is not None:
            # down, never up: at the printed energy the rule still holds
            ei = math.floor(ei * 10 ** rnd) / 10 ** rnd
        eo = m.e_out_rule(k1, el, r1, ei, sh, basis)
        out[el] = (ei, round(eo, rnd) if rnd is not None else eo)
    return out
