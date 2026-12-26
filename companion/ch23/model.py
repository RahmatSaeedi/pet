"""Chapter 23 model: gamma and neutron heating of targets, conduction in
cylinders, gap conductance, convection to the coolant, lumped transients and
screening margins. Pure functions only (no file I/O); every program and test
imports these names.

Units: energies in MeV, lengths in the unit stated in each function (heating
in W/g, densities in g/cm3, conduction in SI: m, W, K). Equation labels refer
to the chapter text (eq-ch23-...).
"""
from __future__ import annotations

import math
from typing import Callable, Sequence

import numpy as np

MEV_J = 1.602176634e-13          # J per MeV (CODATA 2018, exact)
SIGMA_SB = 5.670374419e-8        # W/(m2 K4) (CODATA 2018)
K_B = 1.380649e-23               # J/K (SI, exact)
T0_K = 273.15


# --------------------------------------------------------------------------
# b: where the energy of a fission goes
# --------------------------------------------------------------------------
def shares(parts: dict[str, float], total: float) -> dict[str, float]:
    """Fraction of `total` carried by each part (eq-ch23-share)."""
    return {k: v / total for k, v in parts.items()}


def separation_energy(d_compound: float, d_target: float, d_n: float) -> float:
    """Neutron separation energy S_n of the compound nucleus (A+1) from mass
    excesses in MeV: S_n = Delta(A) + Delta(n) - Delta(A+1) (eq-ch23-sn)."""
    return d_target + d_n - d_compound


def capture_gamma_per_fission(captures: dict[str, float], sn: dict[str, float]) -> float:
    """Capture-gamma energy per fission, MeV: sum of captures per fission x
    S_n of the compound nucleus (eq-ch23-ecap)."""
    return sum(captures[k] * sn[k] for k in captures)


def way_wigner(t_s: float, t_op_s: float, c: float = 0.0622) -> float:
    """Decay power of fission products (beta + gamma) as a fraction of the
    operating power, t_s after shutdown following t_op_s of constant power:
    P_d/P_0 = c [t^-0.2 - (t + T)^-0.2] (eq-ch23-ww; quoted form)."""
    return c * (t_s ** -0.2 - (t_s + t_op_s) ** -0.2)


def way_wigner_rate(t_s: float, c: float = 0.0622) -> float:
    """Decay power per unit fission power, t_s after one short burst of
    fissions, per second of burst: 0.2 c t^-1.2 (eq-ch23-ww-rate)."""
    return 0.2 * c * t_s ** -1.2


def delayed_buildup(t_on_s: float, t_inf_s: float = 1.0e8, c: float = 0.0622,
                    t_min_s: float = 1.0) -> float:
    """Delayed (beta+gamma) power during operation after t_on_s of constant
    power, as a fraction of P_0, integrating the burst response from t_min_s:
    c [t_min^-0.2 - (t_on + t_min)^-0.2]; at t_on -> infinity it tends to
    c t_min^-0.2 (eq-ch23-ww-on)."""
    return c * (t_min_s ** -0.2 - (t_on_s + t_min_s) ** -0.2)


# --------------------------------------------------------------------------
# c: photon energy deposition
# --------------------------------------------------------------------------
def heating_from_energy_flux(psi_mev_cm2_s: float, muen_rho_cm2_g: float) -> float:
    """Gamma heating in W/g from the energy fluence rate psi (MeV/(cm2 s)) and
    the mass energy-absorption coefficient (cm2/g): q = psi (mu_en/rho)
    (eq-ch23-q-psi)."""
    return psi_mev_cm2_s * muen_rho_cm2_g * MEV_J


def mixture_coefficient(mass_fractions: dict[str, float], coeff: dict[str, float]) -> float:
    """Mass coefficient of a mixture (cm2/g) by the weight-fraction rule
    (eq-ch23-mixture)."""
    s = sum(mass_fractions.values())
    if abs(s - 1.0) > 1e-6:
        raise ValueError(f"mass fractions sum to {s}")
    return sum(w * coeff[k] for k, w in mass_fractions.items())


def compound_mass_fractions(formula: dict[str, int], atomic_weight: dict[str, float]) -> dict[str, float]:
    """Mass fractions of a compound from its formula, e.g. {"Te": 1, "O": 2}."""
    m = {el: n * atomic_weight[el] for el, n in formula.items()}
    tot = sum(m.values())
    return {el: v / tot for el, v in m.items()}


def spectrum_average(weights: Sequence[float], values: Sequence[float]) -> float:
    """Energy-weighted average of a coefficient over a group spectrum: the
    weights are the energy fractions of each group (eq-ch23-qbar)."""
    w = np.asarray(weights, float)
    return float(np.dot(w / w.sum(), np.asarray(values, float)))


def interp_loglog(e: float, e_tab: Sequence[float], y_tab: Sequence[float]) -> float:
    """Log-log interpolation of a tabulated coefficient (NIST practice)."""
    le = np.log(np.asarray(e_tab, float))
    ly = np.log(np.asarray(y_tab, float))
    return float(np.exp(np.interp(math.log(e), le, ly)))


def equilibrium_heating(source_w_cm3: float, rho_mix_g_cm3: float) -> float:
    """Infinite uniform medium: absorbed photon power = emitted photon power,
    so the mixture heating is S/rho (W/g) (eq-ch23-equilibrium)."""
    return source_w_cm3 / rho_mix_g_cm3


def material_heating(q_mix: float, muen_material: float, muen_mix: float) -> float:
    """Heating of a small piece of a material placed in the field of the
    mixture: q_i = q_mix (mu_en/rho)_i / (mu_en/rho)_mix (eq-ch23-qi)."""
    return q_mix * muen_material / muen_mix


def sphere_hole_factor(mu_a_cm: float, a_cm: float) -> float:
    """Energy-absorption kernel: heating at the centre of a source-free sphere
    of radius a inside a uniform infinite source, relative to the
    source-everywhere value: exp(-mu_a a) (eq-ch23-sphere)."""
    return math.exp(-mu_a_cm * a_cm)


def kernel_point(mu_a_cm: float, r_cm: np.ndarray) -> np.ndarray:
    """Energy-absorption kernel K(r) = mu_a exp(-mu_a r)/(4 pi r^2), cm^-3
    (eq-ch23-kernel); integrates to 1 over all space."""
    r = np.asarray(r_cm, float)
    return mu_a_cm * np.exp(-mu_a_cm * r) / (4.0 * math.pi * r ** 2)


def line_kernel(mu_a_cm: float, rho_cm: np.ndarray, half_height_cm: float = math.inf,
                n: int = 400) -> np.ndarray:
    """Kernel integrated along an axial line at perpendicular distance rho:
    int K(sqrt(rho^2+z^2)) dz over |z| < H, cm^-2. Uses the substitution
    z = rho tan(theta) so the integrand is smooth."""
    rho = np.atleast_1d(np.asarray(rho_cm, float))
    out = np.empty_like(rho)
    for i, p in enumerate(rho):
        tmax = math.atan(half_height_cm / p) if math.isfinite(half_height_cm) else math.pi / 2
        th = np.linspace(0.0, tmax, n + 1)
        r = p / np.cos(th)
        # dz = p sec^2 dtheta ; r^2 = p^2 sec^2  -> K dz = mu e^{-mu r}/(4 pi p) dtheta
        f = mu_a_cm * np.exp(-mu_a_cm * r) / (4.0 * math.pi * p)
        out[i] = 2.0 * np.trapezoid(f, th)
    return out


def annulus_centre_factor(mu_a_cm: float, r_in_cm: float, r_out_cm: float,
                          r_src: np.ndarray | None = None, s_src: np.ndarray | None = None,
                          half_height_cm: float = math.inf, n_r: int = 400) -> float:
    """Heating on the axis of a cylinder from a source in the annulus
    r_in < r < r_out (infinite or finite height), relative to the value in an
    infinite uniform medium with the same (average) source. The radial source
    shape s(r) (normalised to its area average) may be given (eq-ch23-annulus)."""
    r = np.linspace(r_in_cm, r_out_cm, n_r + 1)
    if r_src is None:
        s = np.ones_like(r)
    else:
        s = np.interp(r, r_src, s_src)
    lk = line_kernel(mu_a_cm, r, half_height_cm)
    return float(np.trapezoid(s * lk * 2.0 * math.pi * r, r))


def square_hole_factor(mu_a_cm: float, half_x_cm: float, half_y_cm: float,
                       n: int = 200) -> float:
    """Heating at the centre of a source-free infinitely long rectangular hole
    (half widths half_x, half_y) in a uniform infinite source, relative to
    the source-everywhere value; numerical: 1 - (inside contribution)."""
    # inside contribution = integral over the rectangle of the line kernel
    x = (np.arange(n) + 0.5) / n * half_x_cm
    y = (np.arange(n) + 0.5) / n * half_y_cm
    xx, yy = np.meshgrid(x, y)
    p = np.sqrt(xx ** 2 + yy ** 2)
    lk = line_kernel_vec(mu_a_cm, p.ravel()).reshape(p.shape)
    inside = 4.0 * lk.sum() * (half_x_cm / n) * (half_y_cm / n)
    return 1.0 - inside


def line_kernel_vec(mu_a_cm: float, rho_cm: np.ndarray, n: int = 200) -> np.ndarray:
    """Vectorised infinite line kernel (see line_kernel)."""
    th = np.linspace(0.0, math.pi / 2 * (1 - 1e-9), n + 1)
    p = np.asarray(rho_cm, float)[:, None]
    r = p / np.cos(th)[None, :]
    f = mu_a_cm * np.exp(-mu_a_cm * r) / (4.0 * math.pi * p)
    return 2.0 * np.trapezoid(f, th, axis=1)


def hole_factor(mu_in: float, mu_out: float, a_cm: float, r_out_cm: float,
                r_src: Sequence[float] | None = None, s_src: Sequence[float] | None = None,
                half_height_cm: float = math.inf, h_ext_cm: float | None = None,
                n_r: int = 400, n_th: int = 400) -> float:
    """Geometry factor G at the centre (midplane, on the axis) of a cylindrical
    hole of radius a (attenuation mu_in, no source) inside a source annulus
    a < r < r_out (attenuation mu_out), relative to an infinite uniform medium
    with the average source (eq-ch23-G):
        G = mu_out * int s(r) w(z) exp(-tau)/(4 pi R^2) dV,
    tau = R [mu_in a/r + mu_out (1 - a/r)] (straight path from the axis).
    s(r) is normalised to an area average of 1 over the annulus by the caller;
    the axial weight w(z) = cos(pi z/H_ext)/<cos> (average 1 over |z| < H/2)
    if h_ext_cm is given, else 1."""
    n_r = max(n_r, int((r_out_cm - a_cm) / 0.02))
    r = np.linspace(max(a_cm, 1e-6), r_out_cm, n_r + 1)
    s = np.ones_like(r) if r_src is None else np.interp(r, r_src, s_src)
    if h_ext_cm is not None and math.isfinite(half_height_cm):
        zz = np.linspace(-half_height_cm, half_height_cm, 2001)
        norm = np.trapezoid(np.cos(np.pi * zz / h_ext_cm), zz) / (2 * half_height_cm)
    else:
        norm = 1.0
    p = r[:, None]
    mu_eff = mu_in * a_cm / p + mu_out * (1.0 - a_cm / p)
    if math.isfinite(half_height_cm):
        tmax = np.arctan(half_height_cm / p)
    else:
        tmax = np.full_like(p, math.pi / 2 * (1 - 1e-12))
    u = np.linspace(0.0, 1.0, n_th + 1)[None, :]
    th = tmax * u
    rr = p / np.cos(th)
    w = np.ones_like(th) if h_ext_cm is None else np.cos(np.pi * p * np.tan(th) / h_ext_cm) / norm
    f = mu_out * np.exp(-mu_eff * rr) * w / (4.0 * math.pi * p)
    out = 2.0 * np.trapezoid(f, u, axis=1) * tmax[:, 0]
    return float(np.trapezoid(s * out * 2.0 * math.pi * r, r))


def chopped_cosine_average(height_cm: float, h_ext_cm: float) -> float:
    """Average of cos(pi z/H_ext) over |z| < H/2: (2 H_ext/(pi H)) sin(pi H/(2 H_ext))."""
    return 2.0 * h_ext_cm / (math.pi * height_cm) * math.sin(math.pi * height_cm / (2.0 * h_ext_cm))


# --------------------------------------------------------------------------
# d: neutron heating, heat sources
# --------------------------------------------------------------------------
def alpha_kin(a: float) -> float:
    """alpha = ((A-1)/(A+1))^2 with A the mass ratio (D-902)."""
    return ((a - 1.0) / (a + 1.0)) ** 2


def mean_loss_fraction(a: float) -> float:
    """Mean fractional energy loss in one isotropic (CM) elastic collision:
    (1 - alpha)/2 = 2A/(A+1)^2 (eq-ch23-loss)."""
    return (1.0 - alpha_kin(a)) / 2.0


def neutron_kerma_per_gram(n_per_g: dict[str, float], sigma_b: dict[str, float],
                           a_ratio: dict[str, float], e_mev: float) -> float:
    """Elastic energy deposited per gram per unit neutron flux at energy E:
    sum_i n_i sigma_i (1-alpha_i)/2 E, in MeV cm2/g (eq-ch23-kerma)."""
    return sum(n_per_g[k] * sigma_b[k] * 1e-24 * mean_loss_fraction(a_ratio[k]) * e_mev
               for k in n_per_g)


def volumetric_source(q_w_g: float, rho_g_cm3: float) -> float:
    """q''' in W/m3 from W/g and g/cm3 (eq-ch23-qvol)."""
    return q_w_g * rho_g_cm3 * 1.0e6


def linear_heat_rate(q3_w_m3: float, r_m: float) -> float:
    """q' = q''' pi R^2, W/m (eq-ch23-qlin)."""
    return q3_w_m3 * math.pi * r_m ** 2


def chopped_cosine(z_cm: np.ndarray | float, h_ext_cm: float) -> np.ndarray | float:
    """Axial shape cos(pi z / H_ext), z from the midplane."""
    return np.cos(np.pi * np.asarray(z_cm, float) / h_ext_cm)


def self_attenuation_cylinder(mu_cm: float, r_cm: float) -> float:
    """First-order loss of an external isotropic photon field on the axis of a
    long cylinder (thin-target estimate): 1 - mu L for mu L << 1. L is the mean
    path from the surface to the axis over isotropic directions, R/sin(theta)
    averaged over the sphere = pi R/2 (not R, and not the mean chord 2R).
    Not used by the chapter's programs; kept as a library helper."""
    return 1.0 - mu_cm * math.pi * r_cm / 2.0


# --------------------------------------------------------------------------
# e: conduction in cylinders
# --------------------------------------------------------------------------
def solid_cylinder_dt(q3: float, r: float, kappa: float) -> float:
    """Centre minus surface temperature of a solid cylinder with uniform
    source: q''' R^2 / (4 kappa) (eq-ch23-solid)."""
    return q3 * r ** 2 / (4.0 * kappa)


def solid_cylinder_profile(q3: float, r_out: float, kappa: float, r: np.ndarray,
                           t_surface: float) -> np.ndarray:
    """T(r) = T_s + q'''(R^2 - r^2)/(4 kappa) (eq-ch23-solid-profile)."""
    return t_surface + q3 * (r_out ** 2 - np.asarray(r) ** 2) / (4.0 * kappa)


def shell_resistance(r_in: float, r_out: float, kappa: float, length: float = 1.0) -> float:
    """Conduction resistance of a hollow cylinder, K/W: ln(r2/r1)/(2 pi kappa L)
    (eq-ch23-shell)."""
    return math.log(r_out / r_in) / (2.0 * math.pi * kappa * length)


def film_resistance(h: float, r: float, length: float = 1.0) -> float:
    """Convective or gap resistance on a cylindrical surface: 1/(h 2 pi r L)."""
    return 1.0 / (h * 2.0 * math.pi * r * length)


def shell_with_source_dt(q3: float, r_in: float, r_out: float, kappa: float,
                         q_in_lin: float = 0.0) -> float:
    """Temperature drop across a hollow cylinder that carries q_in_lin (W/m)
    entering at r_in AND has its own uniform source q''' (W/m3), all heat
    leaving at r_out (eq-ch23-shell-source):
      dT = q_in ln(r2/r1)/(2 pi k) + q''' [ (r2^2 - r1^2)/2 ... ] solved exactly."""
    # T(r1) - T(r2) = q_in/(2 pi k) ln(r2/r1) + q3/(4k) [ 2 r1^2 ln(r2/r1) - (r2^2 - r1^2) ] * (-1)
    lnr = math.log(r_out / r_in)
    term_in = q_in_lin / (2.0 * math.pi * kappa) * lnr
    term_src = q3 / (4.0 * kappa) * ((r_out ** 2 - r_in ** 2) - 2.0 * r_in ** 2 * lnr)
    return term_in + term_src


def annulus_max_location(r_in: float, r_out: float, t_in: float, t_out: float,
                         q3: float, kappa: float) -> float:
    """Radius of the temperature maximum of an annular source cooled on both
    faces at fixed T_in, T_out. T(r) = -q r^2/(4k) + C1 ln r + C2."""
    a = -q3 / (4.0 * kappa)
    c1 = ((t_out - t_in) - a * (r_out ** 2 - r_in ** 2)) / math.log(r_out / r_in)
    # dT/dr = 2 a r + c1 / r = 0  ->  r^2 = -c1/(2a)
    r2 = -c1 / (2.0 * a)
    return math.sqrt(r2) if r2 > 0 else float("nan")


def kirchhoff_linear(theta: float, kappa0: float, beta: float, t_ref: float) -> float:
    """Inverse Kirchhoff transform for kappa = kappa0 (1 + beta (T - T_ref)):
    Theta = int_{T_ref}^{T} kappa/kappa0 dT' = (T-T_ref) + beta (T-T_ref)^2/2;
    returns T for a given Theta (eq-ch23-kirchhoff-lin)."""
    if beta == 0.0:
        return t_ref + theta
    return t_ref + (-1.0 + math.sqrt(1.0 + 2.0 * beta * theta)) / beta


def porosity_maxwell_eucken(kappa_solid: float, porosity: float, kappa_gas: float = 0.0) -> float:
    """Maxwell-Eucken (dilute spherical pores) effective conductivity:
    k_s (2 k_s + k_g - 2P(k_s - k_g)) / (2 k_s + k_g + P(k_s - k_g)) (eq-ch23-me)."""
    ks, kg, p = kappa_solid, kappa_gas, porosity
    return ks * (2 * ks + kg - 2 * p * (ks - kg)) / (2 * ks + kg + p * (ks - kg))


def porosity_landauer(kappa_solid: float, porosity: float, kappa_gas: float = 0.0) -> float:
    """Landauer's effective-medium relation: solid and gas share the volume on
    equal terms, so the pores may join (open pores)."""
    ks, kg, p = kappa_solid, kappa_gas, porosity
    b = kg * (3 * p - 1) + ks * (2 - 3 * p)
    return 0.25 * (b + math.sqrt(b * b + 8 * ks * kg))


# ----- radial finite volumes ------------------------------------------------
class Layer:
    """One radial layer: outer radius (m), conductivity function k(T) (W/m/K),
    volumetric source (W/m3), name."""

    def __init__(self, name: str, r_out: float, kappa: Callable[[float], float] | float,
                 q3: float, n: int):
        self.name, self.r_out, self.q3, self.n = name, r_out, q3, n
        self.kappa = kappa if callable(kappa) else (lambda t, k=kappa: k)


def thomas(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Tridiagonal solve: a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i (Ch 7)."""
    n = len(d)
    cp, dp = np.zeros(n), np.zeros(n)
    cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.zeros(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def radial_fv(layers: list[Layer], h_out: float, t_bulk: float,
              gaps: dict[int, float] | None = None, tol: float = 1e-8,
              max_iter: int = 200) -> tuple[np.ndarray, np.ndarray, int]:
    """Steady radial conduction in a stack of cylindrical layers (cell-centred
    finite volumes, harmonic face conductances), Robin outer boundary
    -k dT/dr = h (T - T_b), optional interface conductances `gaps`
    {layer index i: h_gap between layer i and i+1} (W/m2/K). Nonlinear k(T)
    by Picard iteration. Returns cell centres (m), T (C) and iterations."""
    gaps = gaps or {}
    edges, kfun, q3, lay = [0.0], [], [], []
    r0 = 0.0
    for j, L in enumerate(layers):
        e = np.linspace(r0, L.r_out, L.n + 1)
        edges.extend(e[1:])
        kfun += [L.kappa] * L.n
        q3 += [L.q3] * L.n
        lay += [j] * L.n
        r0 = L.r_out
    edges = np.array(edges)
    rc = 0.5 * (edges[:-1] + edges[1:])
    q3 = np.array(q3)
    lay = np.array(lay)
    n = len(rc)
    t = np.full(n, t_bulk + 1.0)
    vol = 0.5 * (edges[1:] ** 2 - edges[:-1] ** 2)          # per radian, per metre
    for it in range(1, max_iter + 1):
        k = np.array([kfun[i](t[i]) for i in range(n)])
        a, b, c, d = np.zeros(n), np.zeros(n), np.zeros(n), q3 * vol
        for i in range(n - 1):
            rf = edges[i + 1]
            r_left = math.log(rf / rc[i]) / k[i]
            r_right = math.log(rc[i + 1] / rf) / k[i + 1]
            res = r_left + r_right                      # per radian: dT/(q per rad)
            if lay[i] != lay[i + 1] and lay[i] in gaps:
                res += 1.0 / (gaps[lay[i]] * rf)
            g = 1.0 / res
            b[i] += g
            c[i] -= g
            b[i + 1] += g
            a[i + 1] -= g
        rf = edges[-1]
        res = math.log(rf / rc[-1]) / k[-1] + 1.0 / (h_out * rf)
        b[-1] += 1.0 / res
        d[-1] += t_bulk / res
        t_new = thomas(a, b, c, d)
        if np.max(np.abs(t_new - t)) < tol:
            return rc, t_new, it
        t = t_new
    return rc, t, max_iter


# --------------------------------------------------------------------------
# f: gap conductance
# --------------------------------------------------------------------------
R_GAS = 8.314462618               # J/(mol K) (CODATA 2018)


def mean_speed(t_k: float, m_kg_mol: float) -> float:
    """Mean molecular speed of a Maxwellian gas: sqrt(8 R T/(pi M))."""
    return math.sqrt(8.0 * R_GAS * t_k / (math.pi * m_kg_mol))


def mean_free_path_visc(mu_pa_s: float, rho_kg_m3: float, t_k: float, m_kg_mol: float) -> float:
    """Elementary kinetic theory: mu = rho vbar lambda / 3, so
    lambda = 3 mu / (rho vbar) (eq-ch23-mfp; order-of-magnitude estimate)."""
    return 3.0 * mu_pa_s / (rho_kg_m3 * mean_speed(t_k, m_kg_mol))


def jump_distance(kappa_g: float, t_k: float, p_pa: float, m_kg_mol: float,
                  acc: float, gamma: float = 5.0 / 3.0) -> float:
    """Temperature-jump distance at one wall, Kennard's form as written by
    Lanning and Hann (1975), SI units (eq-ch23-jump):
      g = (2 - a)/a * 1/(1 + gamma) * kappa/(c_v p) * sqrt(2 pi R T / M),
    c_v = R/((gamma - 1) M) per unit mass."""
    cv = R_GAS / ((gamma - 1.0) * m_kg_mol)
    return ((2.0 - acc) / acc / (1.0 + gamma) * kappa_g / (cv * p_pa)
            * math.sqrt(2.0 * math.pi * R_GAS * t_k / m_kg_mol))


def h_gas(kappa_g: float, delta_m: float, g1_m: float, g2_m: float) -> float:
    """Gas-gap conductance with temperature jumps: k_g/(delta + g1 + g2)
    (eq-ch23-hgas)."""
    return kappa_g / (delta_m + g1_m + g2_m)


def eps_effective(eps1: float, eps2: float, r1: float | None = None,
                  r2: float | None = None) -> float:
    """Effective emissivity of two grey surfaces: 1/(1/e1 + (r1/r2)(1/e2 - 1))
    for coaxial cylinders (r1 inner); parallel plates if radii are not given
    (eq-ch23-eps)."""
    ratio = 1.0 if r1 is None or r2 is None else r1 / r2
    return 1.0 / (1.0 / eps1 + ratio * (1.0 / eps2 - 1.0))


def h_radiation(eps_eff: float, t1_k: float, t2_k: float) -> float:
    """Exact radiative conductance sigma e (T1^4 - T2^4)/(T1 - T2) and the
    linearized 4 sigma e T_m^3 agree to second order (eq-ch23-hrad)."""
    if abs(t1_k - t2_k) < 1e-9:
        return 4.0 * SIGMA_SB * eps_eff * t1_k ** 3
    return SIGMA_SB * eps_eff * (t1_k ** 4 - t2_k ** 4) / (t1_k - t2_k)


def h_radiation_linear(eps_eff: float, tm_k: float) -> float:
    return 4.0 * SIGMA_SB * eps_eff * tm_k ** 3


def gap_after_expansion(delta0: float, r_t: float, alpha_t: float, dt_t: float,
                        r_c: float, alpha_c: float, dt_c: float) -> float:
    """Hot gap width from the cold one: the target grows by alpha_t R dT_t and
    the can bore by alpha_c R_c dT_c (eq-ch23-gap-exp). Not below zero."""
    return max(0.0, delta0 - alpha_t * r_t * dt_t + alpha_c * r_c * dt_c)


# --------------------------------------------------------------------------
# g: convection
# --------------------------------------------------------------------------
def hydraulic_diameter_annulus(r_in: float, r_out: float) -> float:
    """D_h = 4 A / P_wetted = 2 (r_out - r_in) for a plain annulus (both
    walls wetted) (eq-ch23-dh)."""
    return 2.0 * (r_out - r_in)


def dittus_boelter(re: float, pr: float, n: float = 0.4) -> float:
    """Nu = 0.023 Re^0.8 Pr^n (heating n = 0.4; quoted correlation)."""
    return 0.023 * re ** 0.8 * pr ** n


def h_convection(rho: float, v: float, d_h: float, mu: float, cp_j: float,
                 kappa: float) -> tuple[float, float, float, float]:
    """Returns (h, Re, Pr, Nu) for water flow (SI)."""
    re = rho * v * d_h / mu
    pr = cp_j * mu / kappa
    nu = dittus_boelter(re, pr)
    return nu * kappa / d_h, re, pr, nu


def coolant_rise(q_total_w: float, mdot_kg_s: float, cp_j: float) -> float:
    """Bulk temperature rise of the coolant: Q/(mdot cp)."""
    return q_total_w / (mdot_kg_s * cp_j)


# --------------------------------------------------------------------------
# h: lumped transients
# --------------------------------------------------------------------------
def biot(h: float, length_m: float, kappa: float) -> float:
    return h * length_m / kappa


def lumped_tau(mass_kg: float, cp_j: float, conductance_w_k: float) -> float:
    """tau = m c / (UA) (Ch 13 lump)."""
    return mass_kg * cp_j / conductance_w_k


def lumped_response(t: np.ndarray, t_start: float, t_final: float, tau: float) -> np.ndarray:
    return t_final + (t_start - t_final) * np.exp(-np.asarray(t) / tau)


def adiabatic_rate(q_w_g: float, cp_j_gk: float) -> float:
    """dT/dt = q/c_p (K/s)."""
    return q_w_g / cp_j_gk


# --------------------------------------------------------------------------
# i: screening
# --------------------------------------------------------------------------
def linear_uncertainty(sens: Sequence[float], u_rel: Sequence[float]) -> float:
    """Combined uncertainty of a temperature rise from relative input
    uncertainties and absolute sensitivities dT/d(ln x) (uncorrelated):
    u_T = sqrt(sum (S_i u_i)^2) (eq-ch23-uT)."""
    return math.sqrt(sum((s * u) ** 2 for s, u in zip(sens, u_rel)))


def screening_margin(t_prop: float, t_calc: float, u_t: float) -> tuple[float, float]:
    """Screening indicator: margin in K and in units of u_T (eq-ch23-margin)."""
    m = t_prop - t_calc
    return m, (m / u_t if u_t > 0 else math.inf)
