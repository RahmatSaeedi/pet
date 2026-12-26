"""Chapter 32 model: source terms (rate, spectrum, place) for the campus.

Pure functions, hand-checkable; data are passed in or read from the
data overlay `photon32`, `o16_np`, `air32`, `ar40` (ENDF/B-VIII.0 decay and
neutron sublibraries, NIST air) by `common.py`. Units: SI-like per function,
stated in each docstring.
"""
from __future__ import annotations

import math

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz

MEV_J = 1.602176634e-13          # J per MeV (CODATA 2018 exact)
N_A = 6.02214076e23              # 1/mol
EV_PER_MEV = 1.0e6


# ------------------------------------------------------------------ basics
def decay_const(half_life_s: float) -> float:
    return math.log(2.0) / half_life_s


def mu_en_air(E_MeV: float, Etab, mutab) -> float:
    """mu_en/rho of dry air (cm2/g) at E, log-log interpolation in NIST table."""
    return float(np.exp(np.interp(np.log(E_MeV), np.log(Etab), np.log(mutab))))


def photons_per_Bq(lines) -> float:
    """Photons emitted per decay: sum of line intensities."""
    return float(sum(y for _, y in lines))


def energy_per_decay_keV(lines) -> float:
    return float(sum(E * y for E, y in lines))


def air_kerma_constant(lines, Etab, mutab) -> float:
    """Unshielded air-kerma rate at 1 m per unit activity, in
    uGy m^2 / (MBq h):  Gamma = sum_i y_i E_i (mu_en/rho)_air(E_i) / (4 pi).
    Per Bq at r = 100 cm: K = (1/(4 pi r^2)) sum y E mu_en/rho [MeV cm2/g /cm2]
    -> J/kg via MEV_J and 1000 g/kg."""
    s = 0.0
    for E_keV, y in lines:
        E = E_keV / 1e3
        s += y * E * mu_en_air(E, Etab, mutab)
    # per Bq at 100 cm: MeV/g/s ; to Gy/s: * MEV_J * 1000 ; MBq, h, and r^2 = 1 m^2
    k_gy_s_per_Bq_at_1m = s / (4.0 * math.pi * 1.0e4) * MEV_J * 1.0e3
    return k_gy_s_per_Bq_at_1m * 1.0e6 * 3600.0 * 1.0e6  # uGy/h per MBq at 1 m


# ------------------------------------------------------------------ neutrons
def fission_rate(P_W: float, fissions_per_J: float) -> float:
    return P_W * fissions_per_J


def spectrum_average(E_xs_MeV, xs_b, E_chi_MeV, chi_per_MeV, E_lo=None) -> float:
    """integral sigma(E) chi(E) dE / integral_{E>E_lo} chi dE, in barns.
    chi is a tabulated density (linear interpolation, trapezoid on the union
    grid). E_lo None -> normalise over the whole spectrum."""
    Eu = np.union1d(np.asarray(E_xs_MeV), np.asarray(E_chi_MeV))
    chi = np.interp(Eu, E_chi_MeV, chi_per_MeV, left=0.0, right=0.0)
    sig = np.interp(Eu, E_xs_MeV, xs_b, left=0.0, right=0.0)
    num = _trapz(sig * chi, Eu)
    if E_lo is None:
        den = _trapz(chi, Eu)
    else:
        sel = Eu >= E_lo
        Ef = np.concatenate(([E_lo], Eu[sel]))
        cf = np.interp(Ef, E_chi_MeV, chi_per_MeV, left=0.0, right=0.0)
        den = _trapz(cf, Ef)
    return float(num / den)


def fraction_above(E_chi_MeV, chi_per_MeV, E_cut: float) -> float:
    Eu = np.union1d(np.asarray(E_chi_MeV), [E_cut])
    chi = np.interp(Eu, E_chi_MeV, chi_per_MeV, left=0.0, right=0.0)
    sel = Eu >= E_cut
    return float(_trapz(chi[sel], Eu[sel]) / _trapz(chi, Eu))


def n16_activity_conc(n_O: float, R: float, lam: float, t_core: float) -> float:
    """Activity per cm3 of water leaving the core (Bq/cm3):
    lam N = n_O R (1 - exp(-lam t_core))  (production n_O R, decay lam N)."""
    return n_O * R * (1.0 - math.exp(-lam * t_core))


def after_delay(A: float, lam: float, t: float) -> float:
    return A * math.exp(-lam * t)


# ------------------------------------------------------------------ argon
def ar40_density(rho_air: float, w_Ar: float, theta: float, M_Ar: float) -> float:
    """Ar-40 atoms per cm3 of air."""
    return rho_air * w_Ar * theta * N_A / M_Ar


def disc_axis_flux(phi_in: float, a: float, z: float) -> float:
    """On-axis flux at distance z from a disc of radius a that emits like a
    surface of isotropic flux phi_in on one side:
    phi(z) = (phi_in/2) (1 - z/sqrt(z^2 + a^2))."""
    return 0.5 * phi_in * (1.0 - z / math.sqrt(z * z + a * a))


def tube_production(n40: float, sigma_cm2: float, phi_in: float, a: float, L: float) -> float:
    """Ar-41 atoms per s produced in an air column of radius a, length L,
    from the disc-source flux: n sigma pi a^2 (phi_in/2) [L - (sqrt(L^2+a^2) - a)]."""
    return n40 * sigma_cm2 * math.pi * a * a * 0.5 * phi_in * (
        L - (math.sqrt(L * L + a * a) - a))


def room_flux(S: float, area_cm2: float, albedo: float, p: float = 1.0) -> float:
    """Slow flux of a closed room from a balance: p S = (phi/4) A (1 - alpha).
    p = slow neutrons that the walls give back per fast neutron of the source;
    p = 1 is a ceiling (every neutron becomes slow INSIDE the room)."""
    return 4.0 * p * S / (area_cm2 * (1.0 - albedo))


def thermal_albedo(D: float, kappa: float) -> float:
    """Share of the slow neutrons entering a thick wall that come back out,
    diffusion theory: (1 - 2 D kappa) / (1 + 2 D kappa)."""
    g = 2.0 * D * kappa
    return (1.0 - g) / (1.0 + g)


def slow_escape(x: float, D: float, kappa: float) -> float:
    """Chance that a neutron born slow at depth x of a thick wall comes out of
    the face: exp(-kappa x) / (1 + 2 D kappa)."""
    return math.exp(-kappa * x) / (1.0 + 2.0 * D * kappa)


def slow_return(sig_r: float, D: float, kappa: float) -> float:
    """Slow neutrons that come out of the wall per fast neutron that goes in,
    when they are born slow with density Sigma_R exp(-Sigma_R x)."""
    return sig_r / (sig_r + kappa) / (1.0 + 2.0 * D * kappa)


def saturation_rate(n: float, sigma_cm2: float, phi: float, V: float) -> float:
    return n * sigma_cm2 * phi * V


# ------------------------------------------------------------------ sources
def daughter_ratio(l1: float, l2: float, b: float, T: float) -> float:
    """A2/A1 at the end of an irradiation of length T that makes the mother at a
    constant rate, when the daughter stays in the target (b: feeding fraction).
    A1 = P (1 - e1), A2 = b P [1 - (l2 e1 - l1 e2)/(l2 - l1)], e = exp(-l T)."""
    e1, e2 = math.exp(-l1 * T), math.exp(-l2 * T)
    return b * (1.0 - (l2 * e1 - l1 * e2) / (l2 - l1)) / (1.0 - e1)


def pair(A1: float, A2: float, l1: float, l2: float, b: float, t: float):
    """Activities of mother and daughter a time t after the start values A1, A2."""
    g = b * A1 * l2 / (l2 - l1)
    return A1 * math.exp(-l1 * t), g * math.exp(-l1 * t) + (A2 - g) * math.exp(-l2 * t)


def inventory(times, entries, lam_of):
    """Activity (Bq) at each time of a list of entries (t_in, t_out, A_in, nuc):
    A(t) = A_in exp(-lam (t - t_in)) while t_in <= t < t_out."""
    A = np.zeros((len(times), len(entries)))
    for j, (ti, to, a0, nuc) in enumerate(entries):
        lam = lam_of(nuc)
        for i, t in enumerate(times):
            if ti <= t < to:
                A[i, j] = a0 * math.exp(-lam * (t - ti))
    return A


def uniform_cylinder_escape(mu: float, R: float, n: int = 400) -> float:
    """Uncollided fraction of 511 keV photons leaving, perpendicular to the
    axis of an infinite uniform cylinder of radius R with attenuation mu,
    averaged over the emitting volume (emission isotropic, direction
    perpendicular to the axis, photon reaching a far point): mean of
    exp(-mu d) with d the path from the emission point to the surface along
    the viewing direction (x axis)."""
    xs = (np.arange(n) + 0.5) / n * 2 * R - R
    tot = 0.0
    wt = 0.0
    for y in xs:
        half = math.sqrt(max(R * R - y * y, 0.0))
        # emission points x in [-half, half], viewing toward +x: d = half - x
        m = 400
        x = (np.arange(m) + 0.5) / m * 2 * half - half
        tot += float(np.mean(np.exp(-mu * (half - x)))) * 2 * half
        wt += 2 * half
    return tot / wt
