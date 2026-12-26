"""Chapter 34 model: shielding METHOD for PET/CT, hot lab and cyclotron.

Everything is a teaching calculation. No design goal is stored here: a goal P
is always an argument, taken from the (fictional) jurisdiction register of
the worked example. Units: activity MBq, dose uSv or mSv, length m or cm
(stated in each name), time h unless the name says otherwise.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from homayoun import data  # noqa: E402

E511 = 0.511            # MeV, electron rest energy (annihilation photon)
NA = 6.02214076e23      # 1/mol (CODATA 2018 exact)
R_E = 2.8179403262e-13  # cm, classical electron radius (CODATA 2018)
MEV_J = 1.602176634e-13  # J per MeV


def _sa() -> dict:
    return data.nuclear()["shield_attenuation"]


# ------------------------------------------------------------- attenuation data
def loglog(e: float, xs, ys) -> float:
    """Log-log linear interpolation of a table (xs ascending)."""
    if not xs[0] <= e <= xs[-1]:
        raise ValueError(f"energy {e} MeV outside table {xs[0]}..{xs[-1]}")
    i = max(0, min(len(xs) - 2, int(np.searchsorted(xs, e) - 1)))
    t = (math.log(e) - math.log(xs[i])) / (math.log(xs[i + 1]) - math.log(xs[i]))
    return math.exp(math.log(ys[i]) + t * (math.log(ys[i + 1]) - math.log(ys[i])))


def mu_rho(mat: str, e: float) -> float:
    s = _sa()
    return loglog(e, s["energies_MeV"][mat], s["mu_rho"][mat])


def muen_rho(mat: str, e: float) -> float:
    s = _sa()
    return loglog(e, s["energies_MeV"][mat], s["mu_en_rho"][mat])


def density(mat: str) -> float:
    return _sa()["density_g_cm3"][mat]


def mu_lin(mat: str, e: float = E511) -> float:
    """Linear attenuation coefficient (1/cm) of a shielding material."""
    return mu_rho(mat, e) * density(mat)


# ------------------------------------------------------------------ source term
def n_photons_511() -> float:
    """511 keV photons per F-18 decay (two per annihilation), from the book's data."""
    return data.nuc("F-18")["annihilation_pct"] / 100.0


def gamma_air_kerma(n_gamma: float | None = None) -> float:
    """Air-kerma rate constant at 1 m, uGy m^2 / (MBq h), annihilation photons only.

    Gamma = n * E * (mu_en/rho)_air / (4 pi)   (point source, no body, no air).
    """
    n = n_photons_511() if n_gamma is None else n_gamma
    e_j = E511 * MEV_J
    muen_m2_kg = muen_rho("air", E511) * 0.1       # cm2/g -> m2/kg
    per_s = 1e6 * n * e_j * muen_m2_kg / (4.0 * math.pi)   # Gy m2 / (MBq s)
    return per_s * 3600.0 * 1e6                     # uGy m2 / (MBq h)


def lam_per_min(nuclide: str = "F-18") -> float:
    return math.log(2.0) / data.half_life(nuclide, "min")


def decay_factor(t_min: float, nuclide: str = "F-18") -> float:
    """Activity remaining after t_min minutes."""
    return math.exp(-lam_per_min(nuclide) * t_min)


def time_avg_factor(t_min: float, nuclide: str = "F-18") -> float:
    """R_t = (1 - exp(-lam t)) / (lam t): integrated dose over t relative to A0*t."""
    x = lam_per_min(nuclide) * t_min
    return -math.expm1(-x) / x if x > 0 else 1.0


def tau_h(nuclide: str = "F-18") -> float:
    """Mean life in hours: integral of A/A0 over all time."""
    return data.half_life(nuclide, "h") / math.log(2.0)


# ---------------------------------------------------------------- the barrier
def b_required(p_goal_uSv: float, d_m: float, t_occ: float, u_use: float,
               dose_per_year_at_1m_uSv: float) -> float:
    """Transmission B such that P = T U D1 B / d^2 (D1 = unshielded dose a year at 1 m)."""
    return p_goal_uSv * d_m ** 2 / (t_occ * u_use * dose_per_year_at_1m_uSv)


def archer_b(x_cm: float, a: float, b: float, g: float) -> float:
    """Archer broad-beam transmission B(x) = [(1+b/a) exp(a g x) - b/a]^(-1/g)."""
    return ((1.0 + b / a) * math.exp(a * g * x_cm) - b / a) ** (-1.0 / g)


def archer_x(bt: float, a: float, b: float, g: float) -> float:
    """Inverse of archer_b: thickness (cm) giving transmission bt (bt<1)."""
    if bt >= 1.0:
        return 0.0
    return math.log((bt ** (-g) + b / a) / (1.0 + b / a)) / (a * g)


def narrow_x(bt: float, mat: str, e: float = E511) -> float:
    """Narrow-beam thickness (cm) for transmission bt: x = ln(1/bt)/mu."""
    return 0.0 if bt >= 1.0 else math.log(1.0 / bt) / mu_lin(mat, e)


def tvl(mat: str, e: float = E511) -> float:
    """Narrow-beam tenth-value layer (cm)."""
    return math.log(10.0) / mu_lin(mat, e)


# ---------------------------------------------------------- independent MC
def kn_total_per_electron_cm2(e: float) -> float:
    """Klein-Nishina total cross section per free electron (cm^2), e in MeV."""
    k = e / E511
    a = (1 + k) / k ** 2 * (2 * (1 + k) / (1 + 2 * k) - math.log(1 + 2 * k) / k)
    b = math.log(1 + 2 * k) / (2 * k)
    c = (1 + 3 * k) / (1 + 2 * k) ** 2
    return 2 * math.pi * R_E ** 2 * (a + b - c)


def compton_fraction(mat: str, e: float) -> float:
    """Share of the attenuation at energy e that is free-electron Compton scattering."""
    za = _sa()["z_over_a"][mat]
    sig = kn_total_per_electron_cm2(e) * za * NA   # cm2/g
    return min(1.0, sig / mu_rho(mat, e))


def _kn_sample(e: np.ndarray, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Kahn's rejection sampling of the Klein-Nishina law: (E', cos theta)."""
    k = e / E511
    eps = np.zeros_like(e)
    cost = np.zeros_like(e)
    todo = np.ones(e.shape, dtype=bool)
    while todo.any():
        idx = np.nonzero(todo)[0]
        kk = k[idx]
        r1, r2, r3 = rng.random((3, idx.size))
        first = r1 <= (1 + 2 * kk) / (9 + 2 * kk)
        ep = np.where(first, 1 + 2 * kk * r2, (1 + 2 * kk) / (1 + 2 * kk * r2))
        ct = 1 - (ep - 1) / kk
        acc = np.where(first, r3 <= 4 * (1 / ep - 1 / ep ** 2),
                       r3 <= 0.5 * (ct ** 2 + 1 / ep))
        ok = idx[acc]
        eps[ok] = ep[acc]
        cost[ok] = ct[acc]
        todo[ok] = False
    return e / eps, cost


def _ch33_wall(layers, n: int, seed: int) -> dict:
    """Chapter 33's plane-wall program (weight window, Klein-Nishina on free
    electrons, photoelectric absorbed on the spot, NO coherent scattering)."""
    from homayoun.chapters import load
    ml, m33 = load(33, "model_layers"), load(33, "model")
    name = {"Pb": "lead", "concrete": "concrete"}
    r = ml.plane_wall([(m33.make_medium(name[a]), x) for a, x in layers if x > 0], E511,
                      n_hist=n, seed=seed, chunk=25000)
    return {"B": r["uncollided"] + r["response"], "se": float(r["se_response"]),
            "unscattered": math.exp(-sum(mu_lin(a) * x for a, x in layers)),
            "uncollided_no_coherent": r["uncollided"], "n": n}


def mc_broad_beam(mat: str, x_cm: float, n: int = 200000, seed: int = 34) -> dict:
    """Air-kerma transmission B of a wide parallel 511 keV beam, one slab."""
    return _ch33_wall([(mat, x_cm)], n, seed)


def mc_layers(layers, n: int = 200000, seed: int = 34) -> dict:
    """The same for consecutive slabs [(material, thickness_cm), ...]."""
    return _ch33_wall(layers, n, seed)


def mc_absorb_coherent(mat: str, x_cm: float, n: int = 400000, seed: int = 34,
                       e_cut: float | None = None, drop_coherent: bool = False) -> dict:
    """The first program of this chapter, kept for lesson j6: every coherent
    scattering is counted as an absorption, so B comes out too low.
    Air-kerma transmission of a plane 511 keV beam, normal incidence, slab x_cm.

    Analog Monte Carlo: Klein-Nishina scattering on free electrons, every other
    interaction absorbs; photons below e_cut (default: lowest table energy) are
    absorbed. Transmitted kerma is the planar fluence (1/|cos|) weighted by
    E*(mu_en/rho)_air; B = that over the unshielded value E0*(mu_en/rho)_air(E0).
    Returns B, its standard error and the unscattered share exp(-mu x).
    """
    rng = np.random.default_rng(seed)
    s = _sa()
    emin = s["energies_MeV"][mat][0] if e_cut is None else e_cut
    tab_e = np.array(s["energies_MeV"][mat])
    mu_tab = np.log(np.array(s["mu_rho"][mat]) * s["density_g_cm3"][mat])
    if drop_coherent:           # the one change of lesson j6: the same walk, mu without coherent
        from homayoun.chapters import load
        w = load(33, "model").make_medium({"Pb": "lead", "concrete": "concrete"}[mat])
        mu_tab = np.log(np.asarray(w.mu(tab_e), float))
    kn = np.array([kn_total_per_electron_cm2(float(e)) for e in tab_e])
    pc_tab = np.minimum(1.0, kn * s["z_over_a"][mat] * NA * s["density_g_cm3"][mat] / np.exp(mu_tab))
    ea = np.array(s["energies_MeV"]["air"])
    ka_tab = np.log(np.array(s["mu_en_rho"]["air"]))

    def mu_of(e):
        return np.exp(np.interp(np.log(e), np.log(tab_e), mu_tab))

    def kerma_of(e):
        return e * np.exp(np.interp(np.log(e), np.log(ea), ka_tab))

    z = np.zeros(n)
    mu = np.ones(n)
    e = np.full(n, E511)
    score = np.zeros(n)
    alive = np.ones(n, dtype=bool)
    scattered = np.zeros(n, dtype=bool)
    ref = E511 * muen_rho("air", E511)
    while alive.any():
        i = np.nonzero(alive)[0]
        step = -np.log(1.0 - rng.random(i.size)) / mu_of(e[i])
        z[i] = z[i] + step * mu[i]
        out = z[i] >= x_cm
        back = z[i] < 0.0
        t = i[out]
        score[t] = kerma_of(e[t]) / np.maximum(np.abs(mu[t]), 0.01)
        alive[t] = False
        alive[i[back]] = False
        rest = i[~(out | back)]
        if rest.size == 0:
            continue
        pc = np.interp(e[rest], tab_e, pc_tab)
        comp = rng.random(rest.size) < pc
        alive[rest[~comp]] = False
        r = rest[comp]
        if r.size:
            en, ct = _kn_sample(e[r], rng)
            phi = 2 * math.pi * rng.random(r.size)
            st = np.sqrt(np.maximum(0.0, 1 - ct ** 2))
            sm = np.sqrt(np.maximum(0.0, 1 - mu[r] ** 2))
            mu[r] = mu[r] * ct + sm * st * np.cos(phi)
            e[r] = en
            scattered[r] = True
            alive[r[en < emin]] = False
    bval = score.sum() / (n * ref)
    se = score.std(ddof=1) / math.sqrt(n) / ref
    # histories that crossed the slab with no collision at all: a SAMPLED estimate of
    # exp(-mu x), to be compared with the formula (a test of the sampler itself)
    exited = score > 0
    p_unsc = float(np.count_nonzero(exited & ~scattered)) / n
    se_unsc = math.sqrt(max(p_unsc * (1.0 - p_unsc), 0.0) / n)
    return {"B": bval, "se": se, "unscattered": math.exp(-mu_lin(mat) * x_cm),
            "unscattered_tally": p_unsc, "unscattered_se": se_unsc, "n": n}


# ------------------------------------------------------- moving source (corridor)
def pass_dose_uSv(gamma: float, a_mbq: float, v_m_s: float, d_m: float,
                  body: float = 1.0) -> float:
    """Dose to a still person at perpendicular distance d from a source passing
    on an infinite straight line at speed v: Gamma A body * pi / (v d), v in m/h."""
    return gamma * a_mbq * body * math.pi / (v_m_s * 3600.0 * d_m)


def pass_dose_finite_uSv(gamma: float, a_mbq: float, v_m_s: float, d_m: float,
                         x1_m: float, x2_m: float, body: float = 1.0) -> float:
    """Same, source moving between along-track positions x1 and x2 (m)."""
    return (gamma * a_mbq * body / (v_m_s * 3600.0 * d_m)
            * (math.atan(x2_m / d_m) - math.atan(x1_m / d_m)))


# ---------------------------------------------------------------- cyclotron vault
def neutron_source_per_s(i_ua: float, yield_n_per_p: float) -> float:
    return i_ua * 1e-6 / 1.602176634e-19 * yield_n_per_p


def vault_dose_rate_mSv_h(q_n_s: float, h_pSv_cm2: float, r_in_m: float,
                          t_cm: float, lam_cm: float, outside_m: float = 0.3) -> float:
    """Ambient dose-equivalent rate outside a vault wall of thickness t.

    H = Q h / (4 pi r^2) exp(-t/lam), r = r_in + t + outside (all in cm).
    """
    r_cm = (r_in_m + outside_m) * 100.0 + t_cm
    fluence = q_n_s / (4.0 * math.pi * r_cm ** 2) * math.exp(-t_cm / lam_cm)
    return fluence * h_pSv_cm2 * 1e-12 * 1e3 * 3600.0     # pSv/s -> mSv/h


def vault_thickness_cm(q_n_s: float, h_pSv_cm2: float, r_in_m: float, lam_cm: float,
                       p_goal_mSv_a: float, hours_a: float, t_occ: float,
                       outside_m: float = 0.3) -> float:
    """Wall thickness giving annual dose = P, by bisection (rate falls monotonically)."""
    def annual(t):
        return vault_dose_rate_mSv_h(q_n_s, h_pSv_cm2, r_in_m, t, lam_cm,
                                     outside_m) * hours_a * t_occ
    if annual(0.0) <= p_goal_mSv_a:
        return 0.0
    lo, hi = 0.0, 1000.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if annual(mid) > p_goal_mSv_a:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def hstar_folded(code: str) -> float:
    """h*(10) per neutron (pSv cm2): ICRP 74 table folded with the published
    spectrum of the whole water target (Chapter 32, bins of `code`)."""
    t, p = data.nuclear()["hstar10_neutron"], data.nuclear()["h218o_neutrons"]
    ed, y = np.array(p["edges_MeV"]), np.array(p[code], float)
    mid = np.sqrt(ed[1:] * ed[:-1])
    h = np.exp(np.interp(np.log(mid), np.log(t["E_MeV"]), np.log(t["h"])))
    return float((y * h).sum() / y.sum())


# ----------------------------------------------------------------- waste store
def stored_integral_MBq_h(a0_mbq: float, nuclide: str) -> float:
    """Time integral of the activity of a stored batch decaying freely: A0 tau."""
    return a0_mbq * tau_h(nuclide)


def hand_dose_uSv(gamma: float, a_mbq: float, r_m: float, t_s: float,
                  transm: float = 1.0) -> float:
    """Point-source photon dose to a finger at r metres for t seconds."""
    return gamma * a_mbq * transm * (t_s / 3600.0) / r_m ** 2
