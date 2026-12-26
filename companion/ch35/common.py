"""Chapter 35 shared inputs. Nuclear data come from data/nuclear*.yml,
published ICRP numbers from the register group icrp103 (tag b), teaching
values from the register group ch35 (tag c, A-680 ...). Nothing is typed here
that a data file owns. Chapter 32 owns the point-source constant and this
chapter reads its gammaK.F-18 by name (D-908 owner, U-344 closed). Chapter 34's
barrier.uptake_room.B_required is quoted in the text for orientation only and is
not read by the code; Chapter 33 is not read."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402  (companion/ch35/model.py)

RETRIEVED = "2026-12-24"
F18 = "F-18"


def f18() -> dict:
    n = data.nuc(F18)
    return {"t_half_h": data.half_life(F18, "h"),
            "t_half_s": data.half_life(F18, "s"),
            "t_half_min": data.half_life(F18, "min"),
            "photons_per_decay": n["annihilation_pct"] / 100.0,
            "e_ph_mev": data.constant("me_c2_MeV"),
            "beta_frac": n["beta_plus"]["intensity"] / 100.0,
            "beta_mean_mev": n["beta_plus"]["mean_keV"] / 1000.0}


def muen_air_511() -> float:
    t = data.nuclear()["photon_energy_absorption"]
    e1, e2 = t["energies_MeV"]
    y1, y2 = t["mu_en_rho_cm2_g"]["air"]
    return m.loglog(data.constant("me_c2_MeV"), e1, e2, y1, y2)


def muen_water_511() -> float:
    """(mu_en/rho) of water at 511 keV, log-log from the NIST entries of the
    Chapter 2 overlay (photon_attenuation)."""
    t = data.nuclear()["photon_attenuation"]
    e1, e2 = t["energies_MeV"]
    y1, y2 = t["mu_en_rho_cm2_g"]["water"]
    return m.loglog(data.constant("me_c2_MeV"), e1, e2, y1, y2)


def tissue_over_air() -> float:
    """Ratio of water to air mass energy absorption at 511 keV: absorbed dose
    in soft tissue per unit air kerma under charged-particle equilibrium."""
    return muen_water_511() / muen_air_511()


def gamma_own() -> float:
    """This chapter's own re-computation of Gamma (the lesson derivation)."""
    p = f18()
    return m.air_kerma_rate_constant(p["photons_per_decay"], p["e_ph_mev"], muen_air_511())


def _ch32(key: str) -> float:
    import json
    p = os.path.join(os.path.dirname(HERE), "ch32", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


def patient_factor() -> float:
    """Air kerma of a patient over that of a bare point source with the same
    activity, all photons, 1 m from the body axis (Chapter 32, by name)."""
    return _ch32("patient.self_shield_factor.mc_at_1m")


def effective_per_kerma(geometry: str = "AP") -> float:
    """Effective dose per air kerma at 511 keV (ICRP 116 values), Sv/Gy."""
    return float(data.reg("ch35pub.effective_per_kerma_511keV")[geometry])


def hp10_per_kerma() -> float:
    """Personal dose equivalent at 10 mm per air kerma, normal incidence,
    log-log between 0.5 and 0.6 MeV (IAEA GSR Part 3, Table III.1A)."""
    t = data.reg("ch35pub.hp10_per_kerma")
    e, h = t["energies_MeV"], t["Sv_per_Gy"]
    return m.loglog(data.constant("me_c2_MeV"), e[0], e[1], h[0], h[1])


def gamma_f18() -> float:
    """Air-kerma-rate constant of F-18 (microGy m2 / (MBq h)), unattenuated,
    read by name from Chapter 32 (owner, D-908); Chapter 35 publishes no copy."""
    return _ch32("gammaK.F-18")


def reg(path):
    return data.reg(path)
