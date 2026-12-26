"""The teaching source-term chain and the consequence calculation built on
it.  Inventory -> hold-up decay -> release fraction -> pool retention ->
hall (leak or vented) -> filter -> stack/ground -> plume -> pathways.
Every parameter is a teaching input (register groups source_term, stack,
dose_model); the network and the history are Chapter 22's.  Results are
teaching results, not design values."""
from __future__ import annotations

import functools
import math

import numpy as np

import common as c
from common import m, data

import cloud  # noqa: E402

m22 = c.load(22, "model")
MEV = m.MEV


@functools.lru_cache(maxsize=None)
def network():
    return c.net()


@functools.lru_cache(maxsize=None)
def n_shutdown():
    inv = c.read_inventory()
    net = network()
    return np.array([inv[n] for n in net.names])


@functools.lru_cache(maxsize=None)
def n_at(t_s: float):
    """Atoms of every network nuclide t_s after shutdown (no more fission)."""
    net = network()
    if t_s <= 0:
        return n_shutdown().copy()
    return m22._ode(net, n_shutdown(), (0.0, t_s), [t_s])[:, -1]


def activity(t_s: float):
    net = network()
    return net.lam * n_at(t_s)


def released_activity(category: str, path: str, hold_s: float | None = None):
    """Activity released to the atmosphere (Bq per nuclide) over the whole
    event, for category RC1/RC2 and path 'vented' (filtered, via the stack) or
    'isolated' (hall leakage, unfiltered).  One-hall model with first-order
    removal (leak or ventilation v, decay lam); no ingrowth in the hall."""
    net = network()
    hold = c.reg("source_term.history")["hold_h"] * 3600.0 if hold_s is None else hold_s
    share = c.reg("source_term.history")["element_share"]
    fr = c.reg("source_term.release_fraction")[category]
    df = c.reg("source_term.pool_retention")
    conf = c.reg("source_term.confinement")
    flt = c.reg("source_term.filter")
    A = activity(hold)
    out = np.zeros(len(net.names))
    for i, nm in enumerate(net.names):
        g = c.group_of(nm)
        a0 = A[i] * share * fr[g] / df[g]
        lam = net.lam[i]
        if path == "vented":
            v = conf["vent_rate_per_h"] / 3600.0
            eta = flt[g]
            out[i] = a0 * v / (lam + v) * (1.0 - eta)
        else:
            v = conf["isolated_leak_per_h"] / 3600.0
            out[i] = a0 * v / (lam + v)
    return out


# ---------------------------------------------------------- the dispersion
def met(cls: str):
    mc = c.reg("stability.met_cases")[cls]
    p = c.reg("stability.wind_profile_exponent")[cls]
    return mc["u10_m_s"], p


def sigmas(cls: str, x):
    return m.briggs_sigma(c.reg("dispersion_briggs.open_country")[cls], x)


def chi_q_at(cls: str, x: float, path: str, with_rise: bool = True):
    """Ground-level centreline time-integrated chi/Q per unit release (s/m3)
    at distance x for the stack (vented) or ground (isolated, with wake)
    path, for stability class cls."""
    g = c.reg("stack.geometry")
    u10, p = met(cls)
    sy, sz = sigmas(cls, x)
    if path == "vented":
        u = m.power_law_wind(u10, g["stack_height_m"], p)
        H = g["stack_height_m"]
        if with_rise:
            Fb = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                                 g["exit_temperature_K"], g["ambient_temperature_K"])
            H += m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u,
                                 c.reg("stack.briggs")["momentum_coeff"]) \
                + m.briggs_rise(Fb, u, x, c.reg("stack.briggs")["buoyant_coeff"])
        return float(m.chi_q_ground(u, H, sy, sz)), u, H
    u = m.power_law_wind(u10, 10.0, p)
    sy_e, sz_e = m.wake_sigmas(float(sy), float(sz),
                               g["building_height_m"] * g["building_width_m"], g["wake_c"])
    return float(m.chi_q_ground(u, 0.0, sy_e, sz_e)), u, 0.0


def effective_inhalation(d):
    """Effective dose (Sv) from inhaled iodine vapour, published coefficients."""
    net = network()
    co = c.reg("inhalation_public.effective")
    b = float(data.reg("ch35.intake")["breathing_m3_per_h"]) / 3600.0
    return sum(float(d["T"][net.index(n)]) * b * float(e) for n, e in co.items())


def dose_per_nuclide(Qrel, cls: str, x: float, path: str):
    """Teaching doses at distance x on the centreline for the released
    activities Qrel (Bq per nuclide).  Returns dict of arrays per nuclide:
    time-integrated air conc, cloud gamma dose (Gy, semi-infinite), the same
    integrated over the real plume (cloud.py), thyroid dose (Gy) for iodines, plus
    deposited activity per m2."""
    net = network()
    chi_q, u, H = chi_q_at(cls, x, path)
    geo = cloud.factors(cls, x, path)
    rho = c.air_density_kg_m3()
    th = c.reg("dose_model.thyroid")
    breath = float(data.reg("ch35.intake")["breathing_m3_per_h"]) / 3600.0
    dep = c.reg("source_term.deposition_velocity")
    n = len(net.names)
    T = np.zeros(n)
    cg_inf = np.zeros(n)
    cg_fin = np.zeros(n)
    thy = np.zeros(n)
    dep_a = np.zeros(n)
    for i, nm in enumerate(net.names):
        if Qrel[i] <= 0:
            continue
        lam = net.lam[i]
        tr = math.exp(-lam * x / u)                       # decay in flight
        Ci = Qrel[i] * chi_q * tr                         # Bq s / m3
        T[i] = Ci
        e_em = float(net.e_em[i])
        cg_inf[i] = 0.5 * Ci * e_em * MEV / rho
        cg_fin[i] = cg_inf[i] * cloud.at_energy(geo, e_em)
        if nm.startswith("I-"):
            tl = math.log(2.0) / lam / 86400.0
            d, te = m.thyroid_dose_per_bq_intake(tl, float(net.e_lp[i]), e_em, th)
            thy[i] = Ci * breath * d
        dep_a[i] = dep[c.group_of(nm)] * Ci
    return {"T": T, "cg_inf": cg_inf, "cg_fin": cg_fin, "thy": thy, "dep": dep_a,
            "chi_q": chi_q, "u": u, "H": H}


# ---------------------------------------------------------------- pathways
def photon_E(e_em: float) -> float:
    """Effective photon energy (MeV) of a nuclide with e_em MeV of photons
    per decay: min(e_em, cap), cap = 0.7 MeV (teaching, A-774), floor 0.05."""
    cap = c.reg("dose_model.ground")["photon_energy_cap_MeV"]
    return min(max(e_em, 0.05), cap)


def ground_dose(Qrel, cls: str, x: float, path: str):
    """Ground-shine kerma (Gy) over the stay, per nuclide, from the uncollided
    infinite-plane formula with decay during the stay, shielding and
    roughness factors.  Also returns the deposited activity (Bq/m2)."""
    net = network()
    d = dose_per_nuclide(Qrel, cls, x, path)
    gp = c.reg("dose_model.ground")
    T = gp["stay_h"] * 3600.0
    out = np.zeros(len(net.names))
    for i, nm in enumerate(net.names):
        S = d["dep"][i]
        if S <= 0 or net.e_em[i] <= 0:
            continue
        e = float(net.e_em[i])
        Ep = photon_E(e)
        mu = c.mu_air(Ep)
        men = c.mu_en_rho_air(Ep)
        k = m.ground_plane_uncollided(S, e, men, mu, gp["detector_height_m"])
        lam = net.lam[i]
        out[i] = k * (1.0 - math.exp(-lam * T)) / lam * gp["shielding_factor"] \
            * gp["roughness_factor"]
    return out, d["dep"]


def milk_thyroid(dep_I131: float):
    """Thyroid dose (Gy) of a child from I-131 milk, per Bq/m2 scaled by the
    deposit: intake = F_m Q_cow (r/Y) V_milk / (lam_phys + lam_weather)."""
    mk = c.reg("dose_model.milk")
    net = network()
    lam_p = float(net.lam[net.index("I-131")])
    lam_w = math.log(2.0) / (mk["weathering_half_life_d"] * 86400.0)
    per_day_milk = mk["milk_transfer_d_per_L"]                 # d/L
    c_grass0 = dep_I131 * mk["interception"] / mk["yield_kg_m2"]   # Bq/kg
    # milk concentration (Bq/L) = F_m (d/L) * intake (kg/d) * C_grass(t)
    c_milk0 = per_day_milk * mk["cow_intake_kg_d"] * c_grass0
    intake = c_milk0 * mk["child_milk_L_d"] / ((lam_p + lam_w) * 86400.0)   # Bq
    th = c.reg("dose_model.thyroid")
    tl = math.log(2.0) / lam_p / 86400.0
    d, te = m.thyroid_dose_per_bq_intake(tl, float(net.e_lp[net.index("I-131")]),
                                         float(net.e_em[net.index("I-131")]), th)
    return intake * d, intake
