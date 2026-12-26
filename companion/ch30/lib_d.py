"""Chapter 30, helper B: functions of the gamma-spectrometry lessons (d).

Pure functions, tested in companion/tests/test_ch30_d.py. Teaching models:
nothing here is an instrument setting, a limit or a procedure.
"""
from __future__ import annotations

import math

import numpy as np

import model as m

MC2 = 510.99895          # keV, electron rest energy (CODATA 2018)
R_E = 2.8179403262e-13   # cm, classical electron radius (CODATA 2018)


def compton_edge(e_kev: float) -> float:
    """Largest electron energy in a Compton event: E^2 / (E + mc^2/2)."""
    return e_kev * e_kev / (e_kev + MC2 / 2.0)


def backscatter_energy(e_kev: float) -> float:
    """Photon energy after 180 degree scattering: E - E_edge."""
    return e_kev - compton_edge(e_kev)


def kn_dsigma_dt(t_kev: np.ndarray, e_kev: float) -> np.ndarray:
    """Klein-Nishina cross section per unit electron energy (cm2/keV)."""
    a = e_kev / MC2
    s = np.asarray(t_kev, dtype=float) / e_kev
    out = np.zeros_like(s)
    ok = (s >= 0) & (s <= compton_edge(e_kev) / e_kev)
    sk = s[ok]
    out[ok] = (math.pi * R_E ** 2 / (MC2 * a * a)
               * (2.0 + sk ** 2 / (a * a * (1 - sk) ** 2)
                  + sk / (1 - sk) * (sk - 2.0 / a)))
    return out


def kn_total(e_kev: float) -> float:
    """Klein-Nishina total cross section per electron (cm2)."""
    a = e_kev / MC2
    return 2 * math.pi * R_E ** 2 * (
        (1 + a) / a ** 2 * (2 * (1 + a) / (1 + 2 * a) - math.log(1 + 2 * a) / a)
        + math.log(1 + 2 * a) / (2 * a) - (1 + 3 * a) / (1 + 2 * a) ** 2)


def escape_peaks(e_kev: float) -> tuple[float, float]:
    """Single- and double-escape energies after pair production."""
    return e_kev - MC2, e_kev - 2.0 * MC2


def smear(src_e: np.ndarray, src_w: np.ndarray, chan: np.ndarray, fwhm_fn) -> np.ndarray:
    """Spread weights w at energies E over channels (width 1 keV) with a
    Gaussian of the FWHM at each source energy (bin-centre rule)."""
    out = np.zeros(len(chan))
    lo = chan - 0.5
    hi = chan + 0.5
    from math import erf
    for e, w in zip(src_e, src_w):
        if w <= 0:
            continue
        sg = m.sigma_from_fwhm(fwhm_fn(max(e, 1.0)))
        i0 = max(0, int(e - 6 * sg) - 1)
        i1 = min(len(chan), int(e + 6 * sg) + 2)
        z1 = (lo[i0:i1] - e) / (sg * math.sqrt(2))
        z2 = (hi[i0:i1] - e) / (sg * math.sqrt(2))
        out[i0:i1] += w * 0.5 * np.array([erf(b) - erf(a) for a, b in zip(z1, z2)])
    return out


def spectrum_mean(e_gamma: float, n_peak: float, pt: float, chan: np.ndarray,
                  fwhm_fn, back_frac: float = 0.0) -> np.ndarray:
    """Expected counts per 1-keV channel of a single line: full-energy peak
    of n_peak counts, Compton continuum with the Klein-Nishina shape holding
    n_peak (1/pt - 1) counts, and an optional backscatter peak."""
    fine = np.arange(0.05, compton_edge(e_gamma) + 20.0, 0.1)
    kn = kn_dsigma_dt(fine, e_gamma)
    w = kn / kn.sum()
    n_comp = n_peak * (1.0 / pt - 1.0)
    cont = smear(fine, w * n_comp * (1.0 - back_frac), chan, fwhm_fn)
    peak = smear(np.array([e_gamma]), np.array([n_peak]), chan, fwhm_fn)
    back = smear(np.array([backscatter_energy(e_gamma)]),
                 np.array([n_comp * back_frac]), chan, fwhm_fn)
    return peak + cont + back


# ------------------------------------------------------------- resolution
FWHM_K = 2.0 * math.sqrt(2.0 * math.log(2.0))   # 2.3548


def carriers(e_kev: float, w_ev: float) -> float:
    """Mean number of charge-carrier pairs n = E / w."""
    return e_kev * 1000.0 / w_ev


def fano_fwhm_kev(e_kev: float, fano: float, w_ev: float) -> float:
    """Statistical part of the HPGe width, 2.355 sqrt(F w E), in keV."""
    return FWHM_K * math.sqrt(fano * w_ev / 1000.0 * e_kev)


def nai_photoelectrons(frac_662: float) -> float:
    """Photoelectrons at 662 keV from the relative width 2.355/sqrt(N)."""
    return (FWHM_K / frac_662) ** 2


def doublet_valley(sep: float, fwhm: float, ratio: float = 1.0) -> float:
    """Sum of two Gaussians of equal width (areas 1 and ratio): value at the
    midpoint divided by the lower of the two maxima' values; 1.0 means the
    dip has disappeared. Peaks are taken at their own centres."""
    sg = fwhm / FWHM_K

    def g(x, mu):
        return math.exp(-0.5 * ((x - mu) / sg) ** 2)
    f = lambda x: g(x, 0.0) + ratio * g(x, sep)
    mid = f(sep / 2.0)
    return mid / min(f(0.0), f(sep))


# ------------------------------------------------------------ peak area
def gauss_bins(chan: np.ndarray, mu: float, area: float, fwhm: float) -> np.ndarray:
    """Expected counts per 1-keV channel of a Gaussian line of given area."""
    return smear(np.array([mu]), np.array([area]), chan, lambda e: fwhm)


def roi_from_counts(counts: np.ndarray, i0: int, n: int, m_side: int,
                    gap: int = 2) -> tuple[float, float, float, float, float]:
    """ROI of n channels starting at index i0 (inclusive); sidebands of
    m_side channels each, separated from the ROI by `gap` channels.
    Returns G, B1, B2, N, u."""
    g = float(counts[i0:i0 + n].sum())
    b1 = float(counts[i0 - gap - m_side:i0 - gap].sum())
    b2 = float(counts[i0 + n + gap:i0 + n + gap + m_side].sum())
    net, u = m.roi_net(g, b1, b2, n, m_side)
    return g, b1, b2, net, u


def two_gauss_model(x, a0, a1, s1, s2, mu1, mu2, fwhm):
    """Linear background plus two Gaussian lines integrated over 1-keV bins
    (areas s1, s2); centres and width are fixed by the caller."""
    sg = fwhm / FWHM_K
    from scipy.special import erf
    out = a0 + a1 * (x - x.mean())
    for s, mu in ((s1, mu1), (s2, mu2)):
        z1 = (x - 0.5 - mu) / (sg * math.sqrt(2))
        z2 = (x + 0.5 - mu) / (sg * math.sqrt(2))
        out = out + s * 0.5 * (erf(z2) - erf(z1))
    return out
