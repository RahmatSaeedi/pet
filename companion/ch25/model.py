"""Chapter 25 model: activation with burn-out, indirect routes, specific
activity, impurities and the optimal irradiation time.

Units: seconds, cm, barn for the inputs, per-second for every rate. A "rate"
below is always a first-order constant (1/s) for ONE atom.

Flux convention (D-904): thermal reactions use phi_th = n_th v0 together with
2200 m/s cross sections (Westcott g for a non-1/v absorber); epithermal
reactions use phi_epi = phi_th / f per unit lethargy with the infinite-dilution
resonance integral I0 (Hogdahl). Absolute fluxes come only from the Chapter 10
hand-over.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, minimize_scalar

from homayoun import data
from homayoun.chapters import load

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
BARN = 1.0e-24
NA = 6.02214076e23
DAY = 86400.0
HOUR = 3600.0
LN2 = math.log(2.0)
HANDOVER10 = os.path.join(ROOT, "companion", "ch10", "expected",
                          "trap_flux_handover.json")


# ----------------------------------------------------------------- data
def lam(nuc: str) -> float:
    """Decay constant (1/s) from the stored half-life."""
    return LN2 / data.half_life(nuc, "s")


def xs(nuc: str, key: str = "sigma_g") -> float:
    return float(data.nuclear()["neutron_xs"]["nuclides"][nuc][key]["value"])


def act(key: str) -> float:
    return float(data.nuclear()["activation_ch25"][key]["value"])


def molar(nuc: str) -> float:
    """Atomic mass (g/mol) of a nuclide from the AME2020 mass excess."""
    a = int(nuc.split("-")[1].rstrip("m"))
    return a + data.mass_excess(nuc) / data.constant("u_c2_MeV")


def element_weight(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def handover10() -> dict:
    with open(HANDOVER10, encoding="utf-8") as fh:
        return json.load(fh)["fluxes"]


# ------------------------------------------------------------- positions
def centre_phi_th_ratio(f_centre: float) -> float:
    """phi_th / phi_2 for a spectrum with ratio f, by Chapter 6's conversion of
    an ANL thermal-group flux (the same call as Chapter 18, ds2_positions)."""
    lb = load(6, "lesson_benchmark")
    e_lo, _ = lb.inp.reg("spectra06.anl_bounds_eV")
    t = lb.inp.reg("hrr.water_temperature_benchmark") + 273.15
    t0, mult = lb.inp.conv("T0_K"), lb.inp.reg("spectra06.joining_kT")
    return float(lb.m.thermal_from_group_given_f(1.0, f_centre, e_lo, t, mult, t0))


def positions() -> dict:
    """Irradiation positions: phi_th (n_th v0), f = phi_th / phi_epi, source key.

    trap : volume mean of the water-filled trap, ANL BOL, phi_th from the
           Chapter 10 hand-over (f = 23, the trap MEAN, register A-100)
    core : fuel-region average, ANL BOL (f = 5.4, register A-100)
    trap_centre : trap-centre line (axial average). Its own spectrum ratio
           f = 35 (A-100 note, register ch25.trap_centre_f) and phi_th from the
           ANL centre group flux with Chapter 6's conversion for that f.
    Every f is that of the position WITHOUT a target; a target lowers it.
    """
    h = handover10()
    f = data.reg("spectra06.f_ratio")
    phi_trap = h["anl.bol.phi_th.trap_vol_avg.axial_avg"]["value"]
    phi_core = h["anl.bol.phi_th.fuel_avg.axial_avg"]["value"]
    f_c = float(data.reg("ch25.trap_centre_f"))
    phi_c = (h["anl.bol.phi2.trap_centre.axial_avg"]["value"]
             * centre_phi_th_ratio(f_c))
    return {
        "trap": {"phi_th": phi_trap, "f": float(f[0]),
                 "key": "anl.bol.phi_th.trap_vol_avg.axial_avg"},
        "core": {"phi_th": phi_core, "f": float(f[1]),
                 "key": "anl.bol.phi_th.fuel_avg.axial_avg"},
        "trap_centre": {"phi_th": phi_c, "f": f_c,
                        "key": "anl.bol.phi2.trap_centre.axial_avg x "
                               "Chapter 6 phi_th/phi2 at f = 35"},
    }


def fast_flux_core() -> float:
    """ANL core-average group-1 flux (E > 5.531 keV), n/(cm2 s). The trap has
    no published fast flux (U-245), so the fast route uses the core value."""
    return float(data.reg("hrr_anl.flux_leu_bol")[0])


def rate_capture(sigma0_b: float, i0_b: float, g: float, pos: dict) -> float:
    """Hogdahl rate per atom, 1/s: g sigma0 phi_th + I0 phi_th / f."""
    return (g * sigma0_b * pos["phi_th"]
            + i0_b * pos["phi_th"] / pos["f"]) * BARN


def lu176_g() -> float:
    """Westcott g of Lu-176 at the inlet temperature, rebuilt from the
    ENDF/B-VIII.0 resonance parameters exactly as Chapter 6 (WE 6-3) does."""
    m6 = load(6, "model")
    i6 = load(6, "inputs")
    t_k = float(data.reg("hrr.inlet_temperature")) + 273.15
    r = i6.resonances("Lu-176")
    return float(m6.westcott_g_resonances(r["rows"], r["awr"], r["spin"], t_k))


# ------------------------------------------------------- analytic two-step
def two_step(n0: float, p: float, b: float, a: float, t):
    """Product atoms N2(t) for  N1' = -b N1,  N2' = p N1 - a N2,  N2(0)=0.

    n0 target atoms; p production rate per target atom (1/s); b target
    removal rate (1/s); a product removal rate = decay + burn-out (1/s).
    N2 = p n0 (e^{-b t} - e^{-a t}) / (a - b); the a = b limit is p n0 t e^{-a t}.
    """
    t = np.asarray(t, float)
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    d = a - b
    same = np.abs(d) < 1e-9 * np.maximum(a, b)
    safe = np.where(same, 1.0, d)
    general = p * n0 * (np.exp(-b * t) - np.exp(-a * t)) / safe
    limit = p * n0 * t * np.exp(-a * t)
    out = np.where(same, limit, general)
    return out if out.ndim else float(out)


def t_max(b: float, a: float) -> float:
    """Time of the maximum of the product: t* = ln(a/b) / (a - b)."""
    if abs(a - b) < 1e-9 * max(a, b):
        return 1.0 / a
    return math.log(a / b) / (a - b)


def n_max(n0: float, p: float, b: float, a: float) -> float:
    """Maximum number of product atoms, from the two-step solution."""
    return float(two_step(n0, p, b, a, t_max(b, a)))


def saturation_with_burnout(p: float, n0: float, a: float) -> float:
    """Product atoms in the limit of a constant target (b -> 0), t -> inf:
    N2 = p n0 / a with a = lambda + sigma_burn phi."""
    return p * n0 / a


def simple_growth(p: float, n0: float, lam_: float, t):
    """Chapter 3 growth: constant target, no burn-out: N = p n0 (1-e^{-lam t})/lam."""
    t = np.asarray(t, float)
    return p * n0 * (1.0 - np.exp(-lam_ * t)) / lam_


# --------------------------------------------------- general linear network
class Network:
    """Linear first-order network N' = M N for the atoms of several nuclides.

    names   : list of labels
    removal : total removal rate of each node (1/s) while irradiating
    feed    : dict {(i, j): rate_i_to_j (1/s)}  production of j from i
    decay   : decay constant of each node (1/s) (used when the flux is off)
    decay_feed : dict {(i, j): lambda_i * branch} feeding by decay only
    The irradiated matrix has removal and feed (capture) AND decay feed; the
    cooling matrix has only decay terms.
    """

    def __init__(self, names, lam_, cap_removal, cap_feed, decay_feed):
        self.names = list(names)
        self.k = len(names)
        self.lam = np.array(lam_, float)
        self.cap_removal = np.array(cap_removal, float)
        self.cap_feed = dict(cap_feed)
        self.decay_feed = dict(decay_feed)

    def matrix(self, on: bool = True) -> np.ndarray:
        m = np.zeros((self.k, self.k))
        for i in range(self.k):
            m[i, i] = -self.lam[i] - (self.cap_removal[i] if on else 0.0)
        for (i, j), r in self.decay_feed.items():
            m[j, i] += r
        if on:
            for (i, j), r in self.cap_feed.items():
                m[j, i] += r
        return m

    def advance(self, n: np.ndarray, t: float, on: bool) -> np.ndarray:
        return expm(self.matrix(on) * t) @ np.asarray(n, float)

    def history(self, n0, segments):
        """Apply segments [(duration_s, on_bool), ...]; return final N."""
        n = np.asarray(n0, float)
        for dur, on in segments:
            n = self.advance(n, dur, on)
        return n

    def series(self, n0, t_grid, on=True):
        return np.array([self.advance(n0, t, on) for t in t_grid])


def three_member(n0: float, p12: float, a1: float, a2: float, a3: float,
                 f23: float, t):
    """Product N3(t) of the chain 1 -> 2 -> 3 with removal rates a_i
    (decay + burn-out), capture feeding 1->2 at p12 per atom, and feeding
    2 -> 3 only by the DECAY part: f23 (1/s) = lambda_2 x branch.

    N3 = p12 f23 n0 [ e^{-a1 t}/((a2-a1)(a3-a1))
                    + e^{-a2 t}/((a1-a2)(a3-a2))
                    + e^{-a3 t}/((a1-a3)(a2-a3)) ]
    (all a_i different).
    """
    t = np.asarray(t, float)
    c = p12 * f23 * n0
    return c * (np.exp(-a1 * t) / ((a2 - a1) * (a3 - a1))
                + np.exp(-a2 * t) / ((a1 - a2) * (a3 - a2))
                + np.exp(-a3 * t) / ((a1 - a3) * (a2 - a3)))


# ----------------------------------------------------------- activity etc.
def activity(n_atoms, lam_):
    return np.asarray(n_atoms, float) * lam_


def decay_factor(lam_: float, t: float) -> float:
    return math.exp(-lam_ * t)


def atoms_in(mass_g: float, nuc: str, theta: float, el: str) -> float:
    """Atoms of nuclide `nuc` in `mass_g` grams of ELEMENT `el` whose atom
    fraction of that nuclide is theta (mean molar mass of the element)."""
    return mass_g * NA / element_weight(el) * theta


def carrier_free_sa(nuc: str) -> float:
    """Carrier-free specific activity, Bq per gram of the nuclide."""
    return lam(nuc) * NA / molar(nuc)


# ------------------------------------------------------------ optimisation
def optimum_rate(f, tau: float, t_hi: float):
    """Maximise f(T)/(T + tau) over T in (0, t_hi]; returns (T*, value)."""
    res = minimize_scalar(lambda T: -f(T) / (T + tau), bounds=(1e-6, t_hi),
                          method="bounded", options={"xatol": 1e-4})
    return res.x, -res.fun


def optimum_simple_rate(lam_: float, tau: float) -> float:
    """Solve e^{lam T} = 1 + lam (T + tau) for T > 0 (no burn-out):
    maximum of (1 - e^{-lam T})/(T + tau). Bisection on the root."""
    g = lambda T: math.exp(lam_ * T) - 1.0 - lam_ * (T + tau)
    hi = 1.0 / lam_
    while g(hi) < 0:
        hi *= 2
    return brentq(g, 1e-12 / lam_, hi)
