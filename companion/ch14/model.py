"""Chapter 14 model: depletion, fission-product poisons and core management.

Pure functions only (no file output). Units: cross sections in barns where
the name says _b, otherwise cm^2; fluxes n/(cm2 s) of the thermal-group
(n vbar) kind of the ANL group fluxes (D-904); times in seconds unless the
name says _d (days) or _h (hours); burnup B in percent of the initial U-235
atoms destroyed (the benchmark definition, TECDOC-233 Fig. 1) unless the
name says _frac.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

BARN = 1.0e-24
DAY = 86400.0
HOUR = 3600.0


# ------------------------------------------------------------ group rates
def group_rate(sig_b: list[float], phi: list[float]) -> float:
    """Reaction rate per atom (1/s): sum_g sigma_g phi_g, sigma in barns."""
    return sum(s * p for s, p in zip(sig_b, phi)) * BARN


def one_group_sigma(sig_b: list[float], phi: list[float]) -> float:
    """Flux-weighted one-group cross section (barns)."""
    return sum(s * p for s, p in zip(sig_b, phi)) / sum(phi)


def thermal_group_sigma(sigma0: float, g: float, ref_group: float,
                        ref_sigma0: float, ref_g: float) -> float:
    """Thermal-group cross section of a nuclide from its 2200 m/s value by the
    Westcott ratio rule (A-260): sigma_3 = sigma0 g * ref_3 / (ref0 g_ref).
    The reference is U-235 fission, whose thermal-group value ANL published."""
    return sigma0 * g * ref_group / (ref_sigma0 * ref_g)


def epithermal_group_sigma(ri: float, e_lo: float, e_hi: float) -> float:
    """Group-average cross section of a 1/E group from a resonance integral."""
    return ri / math.log(e_hi / e_lo)


# ------------------------------------------------------------ burnup units
def fissions_per_mwd(fiss_per_joule: float) -> float:
    """Fissions in one megawatt-day."""
    return fiss_per_joule * 1.0e6 * DAY


def grams(atoms: float, molar_mass: float, n_a: float) -> float:
    return atoms * molar_mass / n_a


def u235_destroyed_per_mwd(fiss_per_joule: float, alpha: float, f235: float,
                           molar_mass: float, n_a: float) -> float:
    """Grams of U-235 destroyed per MWd: fissions/MWd x (U-235 share of the
    fissions) x (1 + alpha) x m/N_A."""
    return fissions_per_mwd(fiss_per_joule) * f235 * (1.0 + alpha) * molar_mass / n_a


def mwd_per_element(b_pct: float, m235_g: float, g_per_mwd: float) -> float:
    """Energy (MWd) an element has delivered when B % of its U-235 is gone."""
    return b_pct / 100.0 * m235_g / g_per_mwd


def mwd_per_kg(b_pct: float, m235_g: float, m_heavy_g: float,
               g_per_mwd: float) -> float:
    """Burnup in MWd per kg of initial heavy metal (uranium)."""
    return mwd_per_element(b_pct, m235_g, g_per_mwd) / (m_heavy_g / 1000.0)


def fima(b_pct: float, m235_g: float, m_heavy_g: float, f_fiss: float) -> float:
    """Fissions per initial heavy-metal atom (FIMA), fraction: destroyed U-235
    times the fission share of a destruction (1/(1+alpha)), over all heavy
    atoms (U-235 and U-238 have nearly the same molar mass)."""
    return b_pct / 100.0 * m235_g * f_fiss / m_heavy_g


# ------------------------------------------------------------ one nuclide
def remaining_constant_flux(sig_a_cm2: float, phi: float, t) -> np.ndarray:
    """N(t)/N0 = exp(-sigma_a phi t): constant flux, no production."""
    return np.exp(-sig_a_cm2 * phi * np.asarray(t, dtype=float))


def remaining_constant_power(rate0: float, t) -> np.ndarray:
    """N(t)/N0 = 1 - rate0 t for a fuel nuclide that alone carries constant
    power (constant destruction rate, rate0 = initial sigma_a phi)."""
    return 1.0 - rate0 * np.asarray(t, dtype=float)


def flux_amplification(remaining_frac) -> np.ndarray:
    """Flux needed at constant power relative to the start: 1/(N/N0)."""
    return 1.0 / np.asarray(remaining_frac, dtype=float)


# ------------------------------------------------------------ xenon, samarium
def lam(t_half_s: float) -> float:
    return math.log(2.0) / t_half_s


def phi_x(lam_x: float, sig_x_cm2: float) -> float:
    """Flux at which xenon burnout equals xenon decay."""
    return lam_x / sig_x_cm2


@dataclass
class Poison:
    """Two-member chain parent (I-135 or Pm-149) -> poison (Xe-135, Sm-149).

    gp, gx: yields (parent cumulative, direct to poison); lp, lx: decay
    constants (1/s; lx = 0 for stable Sm-149); sx: thermal-group absorption
    of the poison (cm^2); sp: absorption of the parent (cm^2, burnout)."""
    gp: float
    gx: float
    lp: float
    lx: float
    sx: float
    sp: float = 0.0

    def equilibrium(self, fiss: float, phi: float) -> tuple[float, float]:
        """(P_eq, X_eq) per unit volume for a fission rate density fiss."""
        p = self.gp * fiss / (self.lp + self.sp * phi)
        x = (self.gx * fiss + self.lp * p) / (self.lx + self.sx * phi)
        return p, x

    # [start: step]
    def step(self, p0: float, x0: float, fiss: float, phi: float,
             t) -> tuple[np.ndarray, np.ndarray]:
        """Exact solution over a period of constant fiss and phi."""
        t = np.asarray(t, dtype=float)
        a = self.lp + self.sp * phi
        mu = self.lx + self.sx * phi
        p_eq = self.gp * fiss / a
        p = p_eq + (p0 - p_eq) * np.exp(-a * t)
        if mu == 0.0:          # stable poison, no flux: X grows from P
            x = x0 + self.gx * fiss * t + self.lp * (p_eq * t + (p0 - p_eq)
                                                     * (-np.expm1(-a * t)) / a)
            return p, x
        x_eq = (self.gx * fiss + self.lp * p_eq) / mu
        if abs(mu - a) < 1e-14 * max(mu, a):
            c_t = self.lp * (p0 - p_eq) * t * np.exp(-a * t)
            x = x_eq + (x0 - x_eq) * np.exp(-mu * t) + c_t
            return p, x
        c = self.lp * (p0 - p_eq) / (mu - a)
        x = x_eq + (x0 - x_eq - c) * np.exp(-mu * t) + c * np.exp(-a * t)
        return p, x
    # [end: step]

    def history(self, phases: list[tuple[float, float, float]], p0: float,
                x0: float, n_per_phase: int = 200):
        """Piecewise-constant history. phases: [(duration_s, fiss, phi)].
        Returns (t, P, X) arrays over the whole history (t from 0)."""
        ts, ps, xs = [np.array([0.0])], [np.array([p0])], [np.array([x0])]
        t0, p, x = 0.0, p0, x0
        for dur, fiss, phi in phases:
            tt = np.linspace(0.0, dur, n_per_phase + 1)[1:]
            pp, xx = self.step(p, x, fiss, phi, tt)
            ts.append(t0 + tt)
            ps.append(pp)
            xs.append(xx)
            t0, p, x = t0 + dur, float(pp[-1]), float(xx[-1])
        return np.concatenate(ts), np.concatenate(ps), np.concatenate(xs)


def worth_equilibrium(gamma_total: float, nu: float, phi: float,
                      phix: float) -> float:
    """First-order equilibrium worth (negative) of a saturating poison:
    rho = -(gamma/nu) phi/(phi + phi_X)  (absorption share of the produced
    neutrons; k close to 1)."""
    return -(gamma_total / nu) * phi / (phi + phix)


def xe_after_shutdown(i0: float, x0: float, lam_i: float, lam_x: float, t):
    """Xenon density after a shutdown from (I0, X0)."""
    t = np.asarray(t, dtype=float)
    return (x0 * np.exp(-lam_x * t)
            + lam_i * i0 / (lam_x - lam_i) * (np.exp(-lam_i * t) - np.exp(-lam_x * t)))


def xe_peak_time(i0: float, x0: float, lam_i: float, lam_x: float) -> float:
    """Time of the post-shutdown xenon maximum (s); 0 if X only falls."""
    a = lam_i * i0 / (lam_x - lam_i)
    arg = lam_x * (a - x0) / (a * lam_i)
    if arg <= 0.0:
        return 0.0
    t = math.log(arg) / (lam_x - lam_i)
    return max(t, 0.0)


def xe_peak_ratio_closed(r: float, lam_i: float, lam_x: float,
                         g_i: float, g_x: float) -> tuple[float, float]:
    """Peak time (s) and X_max/X_eq after a shutdown from equilibrium at
    phi/phi_X = r, in closed form (lesson sec-ch14-e-shutdown).
    lam_I I0/(lam_X X0) = (1 + r) g_i/(g_i + g_x)."""
    q = (1.0 + r) * g_i / (g_i + g_x)                         # lam_I I0 / (lam_X X0)
    a = q * lam_x / (lam_x - lam_i)                           # lam_I I0/((lam_X-lam_I) X0)
    arg = lam_x * (a - 1.0) / (a * lam_i)
    if arg <= 0.0:
        return 0.0, 1.0
    tp = math.log(arg) / (lam_x - lam_i)
    if tp <= 0.0:
        return 0.0, 1.0
    ratio = math.exp(-lam_x * tp) + a * (math.exp(-lam_i * tp) - math.exp(-lam_x * tp))
    return tp, ratio


def dead_time(i0: float, x0: float, lam_i: float, lam_x: float,
              ratio_allowed: float, t_end: float = 5 * DAY) -> tuple[float, float]:
    """Interval (t_on, t_off) in which X(t)/X0 exceeds ratio_allowed after a
    shutdown; (0, 0) if never. Bisection on a fine grid."""
    tp = xe_peak_time(i0, x0, lam_i, lam_x)
    f = lambda t: float(xe_after_shutdown(i0, x0, lam_i, lam_x, t)) / x0 - ratio_allowed
    if f(tp) <= 0.0:
        return 0.0, 0.0

    def root(a, b):
        fa = f(a)
        for _ in range(200):
            m = 0.5 * (a + b)
            if (f(m) > 0) == (fa > 0):
                a, fa = m, f(m)
            else:
                b = m
        return 0.5 * (a + b)
    t_on = 0.0 if f(0.0) > 0 else root(0.0, tp)
    return t_on, root(tp, t_end)


def sm_after_shutdown(p0: float, s0: float) -> float:
    """Samarium-149 long after a shutdown: every Pm-149 atom becomes Sm."""
    return s0 + p0


def flux_weighted_saturation(shape, phi_mean: float, phix: float,
                             weight_power: int = 2) -> float:
    """Worth of an equilibrium saturating poison in a non-uniform flux,
    relative to the same poison at the mean flux everywhere. The local
    absorption is proportional to s(phi) = phi/(phi + phi_X) times the
    fission rate; first-order importance weighting gives the weight phi^2
    (one group, phi* = phi). shape: relative flux samples with mean 1."""
    sh = np.asarray(shape, dtype=float)
    sh = sh / sh.mean()
    ph = phi_mean * sh
    s = ph / (ph + phix)
    w = sh ** weight_power
    s_mean = phi_mean / (phi_mean + phix)
    return float(np.sum(w * s) / np.sum(w)) / s_mean


# ------------------------------------------------------------ two-group cell
def kinf_two_group(row: list[float], d_sa2: float = 0.0) -> float:
    """k_inf of a two-group cell row [D1, D2, Sa1, Sa2, nuSf1, nuSf2, S12,
    kinf] with an extra thermal absorption d_sa2 (1/cm):
    k = (nuSf1 + nuSf2 S12/Sa2) / (Sa1 + S12)."""
    _, _, sa1, sa2, nf1, nf2, s12 = row[:7]
    sa2 = sa2 + d_sa2
    return (nf1 + nf2 * s12 / sa2) / (sa1 + s12)


def adjoint_ratio_inf(row: list[float]) -> float:
    """phi2*/phi1* of the infinite two-group medium: nuSf2/(k Sa2)."""
    k = kinf_two_group(row)
    return row[5] / (k * row[3])


# ------------------------------------------------------------ depletion
CHAIN = ["U-235", "U-236", "U-238", "U-239", "Np-239", "Pu-239", "Pu-240",
         "Pu-241", "Pu-242"]


@dataclass
class ChainData:
    """One-group-per-group microscopic data (barns) for the CHAIN nuclides:
    sa[n] and sf[n] are lists over the energy groups; decay constants lam[n]."""
    sa: dict[str, list[float]]
    sf: dict[str, list[float]]
    lam: dict[str, float] = field(default_factory=dict)


CAPTURE_TO = {"U-235": "U-236", "U-238": "U-239", "Pu-239": "Pu-240",
              "Pu-240": "Pu-241", "Pu-241": "Pu-242"}
DECAY_TO = {"U-239": "Np-239", "Np-239": "Pu-239"}


def burn_matrix(cd: ChainData, phi: list[float]) -> np.ndarray:
    """Rate matrix A (1/s) for dN/dt = A N over CHAIN plus a last row that
    counts fissions (cumulative fissions per unit volume)."""
    n = len(CHAIN)
    a = np.zeros((n + 1, n + 1))
    idx = {k: i for i, k in enumerate(CHAIN)}
    for k in CHAIN:
        i = idx[k]
        ra = group_rate(cd.sa.get(k, [0.0] * len(phi)), phi)
        rf = group_rate(cd.sf.get(k, [0.0] * len(phi)), phi)
        lk = cd.lam.get(k, 0.0)
        a[i, i] -= ra + lk
        if k in CAPTURE_TO:
            a[idx[CAPTURE_TO[k]], i] += ra - rf
        if k in DECAY_TO:
            a[idx[DECAY_TO[k]], i] += lk
        a[n, i] += rf
    return a


def fission_rate(cd: ChainData, phi: list[float], n: np.ndarray) -> float:
    return sum(group_rate(cd.sf.get(k, [0.0] * len(phi)), phi) * n[i]
               for i, k in enumerate(CHAIN))


def fission_split(cd: ChainData, phi: list[float], n: np.ndarray) -> dict:
    """Fission rate of each nuclide as a share of the total."""
    rates = {k: group_rate(cd.sf.get(k, [0.0] * len(phi)), phi) * n[i]
             for i, k in enumerate(CHAIN)}
    tot = sum(rates.values())
    return {k: v / tot for k, v in rates.items() if v > 0.0}


def deplete_constant_power(cd: ChainData, shape: list[float], n0: np.ndarray,
                           fiss_target: float, dt: float, steps: int,
                           expm=None, corrector: bool = True):
    """Constant power, fixed flux shape; predictor-corrector amplitude."""
    if expm is None:
        from scipy.linalg import expm as _e
        expm = _e
    n = np.append(np.asarray(n0, dtype=float), 0.0)
    out, amps, ts = [n.copy()], [], [0.0]
    for s in range(steps):
        # [start: deplete]
        a0 = fiss_target / fission_rate(cd, shape, n)
        phi0 = [a0 * p for p in shape]
        n_pred = expm(burn_matrix(cd, phi0) * dt) @ n
        amp = a0
        if corrector:
            a1 = fiss_target / fission_rate(cd, shape, n_pred)
            amp = 0.5 * (a0 + a1)
            n = expm(burn_matrix(cd, [amp * p for p in shape]) * dt) @ n
        else:
            n = n_pred
        # [end: deplete]
        out.append(n.copy())
        amps.append(amp)
        ts.append(ts[-1] + dt)
    return np.array(ts), np.array(out), np.array(amps)


def explicit_euler_chain(a: np.ndarray, n0: np.ndarray, dt: float,
                         steps: int) -> np.ndarray:
    """Explicit Euler for dN/dt = A N (constant A): N_{k+1} = (I + A dt) N_k."""
    m = np.eye(a.shape[0]) + a * dt
    n = np.asarray(n0, dtype=float).copy()
    for _ in range(steps):
        n = m @ n
    return n


def pu239_short_time(n28: float, rc28: float, t) -> np.ndarray:
    """Pu-239 atoms at short times, neglecting the U-239/Np-239 delay and
    the burnout of Pu-239: N49 = N28 sigma_c28 phi t."""
    return n28 * rc28 * np.asarray(t, dtype=float)


def pu239_constant_flux(n28: float, rc28: float, ra49: float, t) -> np.ndarray:
    """Pu-239 at constant flux with burnout (delay neglected, N28 constant):
    N49 = N28 (rc28/ra49) (1 - exp(-ra49 t))."""
    t = np.asarray(t, dtype=float)
    return n28 * rc28 / ra49 * (-np.expm1(-ra49 * t))


def chain_delay_lag(lam_u239: float, lam_np239: float) -> float:
    """Mean time (s) a captured U-238 atom needs to become Pu-239:
    1/lam_U239 + 1/lam_Np239 (sum of the two mean lives)."""
    return 1.0 / lam_u239 + 1.0 / lam_np239


# ------------------------------------------------------------ reactivity
def rho(k: float) -> float:
    return (k - 1.0) / k


def linear_fit(x: list[float], y: list[float]) -> tuple[float, float, float]:
    """Least squares y = a + b x; returns (a, b, max |residual|)."""
    xa, ya = np.asarray(x, float), np.asarray(y, float)
    b, a = np.polyfit(xa, ya, 1)
    res = ya - (a + b * xa)
    return float(a), float(b), float(np.max(np.abs(res)))


def interp(x: float, xs: list[float], ys: list[float]) -> float:
    return float(np.interp(x, xs, ys))


def core_k(burnups: list[float], weights: list[float], kinf_of_b, p_nl: float) -> float:
    """k_eff = P_NL x weighted mean k_inf of the elements (linear reactivity
    model in the k form; equal importance unless weights say otherwise)."""
    w = np.asarray(weights, float)
    kk = np.array([kinf_of_b(b) for b in burnups])
    return p_nl * float(np.sum(w * kk) / np.sum(w))


def core_rho_lrm(burnups: list[float], weights: list[float], rho0: float,
                 slope: float, rho_leak: float) -> float:
    """LRM in the reactivity form: rho_core = <rho0 - A B> - rho_L."""
    w = np.asarray(weights, float)
    b = np.asarray(burnups, float)
    return float(np.sum(w * (rho0 - slope * b)) / np.sum(w)) - rho_leak


def lrm_single_batch(k0: float, a: float, p_nl: float) -> float:
    """Burnup (%) at which a single-batch core reaches k_eff = 1:
    P_NL (k0 - a B1) = 1."""
    return (k0 - 1.0 / p_nl) / a


def lrm_b1_rho(rho0: float, slope: float, rho_leak: float) -> float:
    """Single-batch burnup in the reactivity form: rho0 - A B1 - rho_L = 0."""
    return (rho0 - rho_leak) / slope


def lrm_cycle_burnup(b1: float, n: int) -> float:
    """Cycle burnup step of an N-batch equilibrium core (equal weights):
    Bc = 2 B1 / (N + 1)."""
    return 2.0 * b1 / (n + 1)


def lrm_discharge(b1: float, n: int) -> float:
    return n * lrm_cycle_burnup(b1, n)


def lrm_cycle_weighted(b1: float, weights: list[float]) -> float:
    """Cycle burnup of an N-batch equilibrium core when the batch that has
    spent i cycles in the core (i = 1..N at end of cycle) carries importance
    weight w_i: sum w_i (B1 - i Bc) = 0 -> Bc = B1 sum w / sum i w."""
    w = np.asarray(weights, float)
    i = np.arange(1, len(w) + 1)
    return b1 * float(np.sum(w)) / float(np.sum(i * w))


# ------------------------------------------------------------ burnable absorber
def ba_homogeneous(rho0: float, rate: float, t) -> np.ndarray:
    """Worth (negative) of a dilute, unshielded absorber: rho0 exp(-sigma phi t)."""
    return rho0 * np.exp(-rate * np.asarray(t, dtype=float))


def ba_black_slab_time(n_atoms_cm3: float, thickness_cm: float,
                       phi: float) -> float:
    """Burn-through time (s) of a black absorber slab exposed on both faces
    to an isotropic flux phi: each face receives phi/4, absorbed atoms per
    area n d, so t = n d / (phi/2)."""
    return n_atoms_cm3 * thickness_cm / (0.5 * phi)


def ba_black_slab(rho0: float, t_burn: float, t) -> np.ndarray:
    """Worth of a black slab: constant (surface-limited) until burnt through
    (a teaching limit; the real absorber turns grey near the end)."""
    t = np.asarray(t, dtype=float)
    return np.where(t < t_burn, rho0, 0.0)


# ------------------------------------------------------------ activation
def activity_fraction(lam_: float, segments: list[tuple[float, bool]]) -> float:
    """Activity at the end of a sequence of (duration, irradiating?) segments,
    as a fraction of saturation activity (constant production when on)."""
    a = 0.0
    for dur, on in segments:
        e = math.exp(-lam_ * dur)
        a = a * e + ((1.0 - e) if on else 0.0)
    return a


def loss_planned_day(lam_: float, T: float, ts: float, toff: float) -> float:
    """Loss of end-of-irradiation activity (fraction of saturation) when a
    stop of length toff starts at ts and the target still comes out at the
    planned time T: exact, (1 - e^{-lam toff}) e^{-lam (T - ts - toff)}.
    A stop that runs past T is cut at T."""
    toff = min(toff, T - ts)
    return (1.0 - math.exp(-lam_ * toff)) * math.exp(-lam_ * (T - ts - toff))


def loss_delayed_end(lam_: float, T: float, ts: float, toff: float) -> float:
    """Loss when the irradiation resumes after the stop and runs until the
    full planned irradiation time T is reached (end delayed by toff):
    exact, (1 - e^{-lam ts}) (1 - e^{-lam toff}) e^{-lam (T - ts)}."""
    return ((1.0 - math.exp(-lam_ * ts)) * (1.0 - math.exp(-lam_ * toff))
            * math.exp(-lam_ * (T - ts)))


def loss_by_segments(lam_: float, T: float, ts: float, toff: float,
                     resume_full: bool) -> float:
    """The same two losses from activity_fraction (segment by segment)."""
    a = activity_fraction(lam_, [(T, True)])
    rest = T - ts if resume_full else max(T - ts - toff, 0.0)
    off = toff if resume_full else min(toff, T - ts)
    segs = [(ts, True), (off, False), (rest, True)]
    return a - activity_fraction(lam_, segs)


# ------------------------------------------------------------ economics
def annuity_factor(rate: float, years: float) -> float:
    if rate == 0.0:
        return years
    return (1.0 - (1.0 + rate) ** (-years)) / rate


def cost_per_mwd(price: float, back_end: float, energy_mwd: float,
                 residence_a: float, rate: float, lead_a: float = 0.0) -> float:
    """Levelized fuel cost per MWd of one element: purchase paid lead_a
    before loading, energy delivered evenly over the residence time, back-end
    paid at discharge; all discounted to the loading date."""
    pv_cost = price * (1.0 + rate) ** lead_a + back_end * (1.0 + rate) ** (-residence_a)
    pv_energy = energy_mwd / residence_a * annuity_factor(rate, residence_a)
    return pv_cost / pv_energy
