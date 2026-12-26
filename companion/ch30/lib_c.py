"""Helper functions of the Chapter 30 chamber lessons (sec-ch30-c-*).

Teaching chamber only: register ch30.chamber, ch30.well, ch30.container,
ch30.saturation (A-580 ... A-583) and the NIST tables read through model.py.
Wall-produced electrons and beta bremsstrahlung are not modelled.
"""
from __future__ import annotations

import math

import common as c
import model as m

W_AR = None  # filled lazily from the detector-physics data


def w_ar() -> float:
    """eV per ion pair in argon (data/nuclear.d/ch30.yml)."""
    return float(c.qc()["detector_physics"]["w_ar_eV"]["value"])


def rho_gas() -> float:
    ch = c.t30("chamber")
    return m.gas_density(ch["pressure_atm"], ch["temperature_K"])


def wall_mm() -> float:
    return float(c.t30("chamber")["wall_Al_mm"])


def well() -> dict:
    return c.t30("well")


def g_at(z0: float) -> float:
    w = well()
    return m.geometry_path(z0, w["r_in_cm"], w["r_out_cm"], w["length_cm"])


def z_centre() -> float:
    return well()["length_cm"] / 2.0


def photons(nuc: str) -> list[tuple[float, float]]:
    """(E keV, photons per decay) including the 511 keV pair if the nuclide
    is a positron emitter of the main data file."""
    ann = 0.0 if nuc in c.qc()["calib_sources"] else c.annihilation(nuc)
    return m.photon_lines(c.lines(nuc), ann)


def k_resp(nuc: str, g_cm: float | None = None, transmission=None) -> float:
    """Chamber response K = I/A in pA per MBq at geometry integral g_cm
    (default: the centre of the well)."""
    g = g_at(z_centre()) if g_cm is None else g_cm
    return m.chamber_current_per_mbq(photons(nuc), g, rho_gas(), wall_mm(),
                                     w_ar(), transmission)


def column_rays(z_bottom: float, volume_ml: float, radius_cm: float):
    """3-D rays of a liquid column of the teaching container in the well."""
    w = well()
    return m.column_rays(z_bottom, column_height(volume_ml, radius_cm), radius_cm,
                         float(c.t30("container")["wall_mm"]),
                         w["r_in_cm"], w["r_out_cm"], w["length_cm"])


def k_column(nuc: str, z_bottom: float, volume_ml: float, radius_cm: float,
             container: bool = True) -> float:
    """Response of a liquid column: mean gas path and the loss in water."""
    rays = column_rays(z_bottom, volume_ml, radius_cm)
    tr = (lambda e: m.container_transmission(e, rays)) if container else None
    return k_resp(nuc, m.column_path(rays), tr)


def isomer_photons() -> list[tuple[float, float]]:
    """All gamma lines of Lu-177m from 50 keV up (E keV, per decay)."""
    ls = c.qc()["lu177_pair"]["lu177m_all_gammas"]["E_keV_I_pct"]
    return [(float(e), float(i) / 100.0) for e, i in ls]


def k_isomer() -> float:
    """Response of the chamber to Lu-177m, point source at the centre."""
    return m.chamber_current_per_mbq(isomer_photons(), g_at(z_centre()), rho_gas(),
                                     wall_mm(), w_ar())


def column_height(volume_ml: float, radius_cm: float) -> float:
    return volume_ml / (math.pi * radius_cm ** 2)


def mis_reading(k_x: float, k_set: float) -> float:
    """R/A = K_x / K_set (eq-ch30-read)."""
    return k_x / k_set


def lead_filtered_k(nuc: str, t_mm: float, g_cm: float | None = None) -> float:
    """Response with a lead sleeve: each line is multiplied by exp(-mu rho t)."""
    return k_resp(nuc, g_cm, lambda e: m.lead_transmission(e, t_mm) if e >= 100 else 0.0)
