"""Chapter 20 model: hydraulics of plate-type fuel assemblies (pure functions).

Every function here is a formula built in the chapter's lessons; names follow
the lesson that derives them. SI units throughout (m, s, kg, Pa, N).
No function reads data files: the programs pass register values in
(companion/ch20/common.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache

G = 9.80665                      # m/s2, standard gravity (CODATA conventional)


# ---------------------------------------------------------------- properties
def interp(x: float, xs, ys) -> float:
    """Linear interpolation in a table (xs increasing)."""
    if x <= xs[0]:
        i = 0
    elif x >= xs[-1]:
        i = len(xs) - 2
    else:
        i = max(k for k in range(len(xs) - 1) if xs[k] <= x)
    t = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + t * (ys[i + 1] - ys[i])


# ---------------------------------------------------------------- geometry
def slot_area(w: float, g: float) -> float:
    """Flow area of a rectangular channel w x g (lesson b-geometry)."""
    return w * g


def slot_perimeter(w: float, g: float) -> float:
    """Wetted perimeter of a rectangular channel."""
    return 2.0 * (w + g)


def hydraulic_diameter(area: float, perimeter: float) -> float:
    """D_h = 4 A / P (lesson c-reynolds: from the wall-shear force balance)."""
    return 4.0 * area / perimeter


def slot_dh(w: float, g: float) -> float:
    return hydraulic_diameter(slot_area(w, g), slot_perimeter(w, g))


def reynolds(rho: float, v: float, d: float, mu: float) -> float:
    return rho * v * d / mu


# ---------------------------------------------------------------- laminar flow
def laminar_profile(y: float, g: float, vmean: float) -> float:
    """u(y) between plates y = 0 and y = g with mean velocity vmean
    (lesson c-viscosity): u = 6 vmean (y/g)(1 - y/g)."""
    s = y / g
    return 6.0 * vmean * s * (1.0 - s)


def laminar_dpdx(mu: float, vmean: float, g: float) -> float:
    """Pressure gradient magnitude between infinite plates: 12 mu v / g^2."""
    return 12.0 * mu * vmean / g ** 2


def f_laminar_plates(re: float) -> float:
    """Darcy factor between infinite parallel plates, 96/Re (Re on D_h = 2g)."""
    return 96.0 / re


def fre_rect(alpha: float) -> float:
    """Shah & London (1978) fully developed laminar Darcy f*Re of a rectangular
    duct, alpha = short side / long side (0 < alpha <= 1)."""
    a = alpha
    return 96.0 * (1.0 - 1.3553 * a + 1.9467 * a ** 2 - 1.7012 * a ** 3
                   + 0.9564 * a ** 4 - 0.2537 * a ** 5)


# ---------------------------------------------------------------- turbulent flow
def f_blasius(re: float) -> float:
    """Blasius smooth-tube Darcy factor 0.3164 Re^-0.25 (about 4e3 < Re < 1e5)."""
    return 0.3164 * re ** -0.25


def colebrook_rhs(f: float, re: float, rr: float) -> float:
    """Right side of Colebrook written as a fixed point for x = 1/sqrt(f)."""
    x = 1.0 / math.sqrt(f)
    return -2.0 * math.log10(rr / 3.7 + 2.51 * x / re)


def f_colebrook(re: float, rr: float = 0.0, f0: float = 0.02,
                tol: float = 1e-12, itmax: int = 100):
    """Colebrook (1939) by fixed-point iteration on x = 1/sqrt(f).
    Returns (f, iterations, history of x)."""
    x = 1.0 / math.sqrt(f0)
    hist = [x]
    for k in range(1, itmax + 1):
        xn = -2.0 * math.log10(rr / 3.7 + 2.51 * x / re)
        hist.append(xn)
        if abs(xn - x) < tol:
            return 1.0 / xn ** 2, k, hist
        x = xn
    raise RuntimeError("Colebrook iteration did not converge")


def laminar_equivalent_factor(alpha: float) -> float:
    """D_le / D_h: the diameter that makes the laminar factor of the duct equal
    to the round-tube 64/Re (lesson c-turbulent): 64 / (f Re)_rect."""
    return 64.0 / fre_rect(alpha)


def f_turbulent(re: float, model: str = "blasius", alpha: float = 0.0,
                rr: float = 0.0) -> float:
    """Turbulent Darcy factor: blasius (on D_h), colebrook (on D_h) or
    leq (Colebrook on the laminar-equivalent Reynolds number)."""
    if model == "blasius":
        return f_blasius(re)
    if model == "colebrook":
        return f_colebrook(re, rr)[0]
    if model == "leq":
        return f_colebrook(re * laminar_equivalent_factor(alpha), rr)[0]
    raise ValueError(model)


def f_channel(re: float, alpha: float, model: str = "blasius",
              re_lam: float = 2200.0, re_turb: float = 3000.0,
              rr: float = 0.0) -> float:
    """Darcy factor of a rectangular channel over all regimes (PLTEMP/ANL
    scheme): laminar Shah-London below re_lam, turbulent above re_turb,
    f = (3.75 - 8250/Re)(f_t(3000) - f_l(2200)) + f_l(2200) in between."""
    if re <= re_lam:
        return fre_rect(alpha) / re
    if re >= re_turb:
        return f_turbulent(re, model, alpha, rr)
    fl = fre_rect(alpha) / re_lam
    ft = f_turbulent(re_turb, model, alpha, rr)
    return (3.75 - 8250.0 / re) * (ft - fl) + fl


def entrance_length_laminar(re: float, dh: float, coef: float = 0.011) -> float:
    """Laminar hydrodynamic entrance length coef Re D_h: 0.011 between two wide
    plates, 0.056 in a round tube (99 % of the final centre speed)."""
    return coef * re * dh


# ---------------------------------------------------------------- local losses
def k_expansion(sigma: float) -> float:
    """Borda-Carnot sudden expansion, referred to the upstream (small) velocity:
    K = (1 - sigma)^2, sigma = A_small / A_large (lesson d-expansion)."""
    return (1.0 - sigma) ** 2


def k_contraction_cc(cc: float) -> float:
    """Sudden contraction from the vena-contracta model, referred to the
    downstream velocity: K = (1/Cc - 1)^2 (lesson d-contraction)."""
    return (1.0 / cc - 1.0) ** 2


def cc_weisbach(sigma: float) -> float:
    """Contraction coefficient of a sharp-edged sudden contraction, Weisbach's
    empirical fit mu = 0.63 + 0.37 sigma^3 (sigma = A_small / A_large)."""
    return 0.63 + 0.37 * sigma ** 3


def k_contraction(sigma: float) -> float:
    """Sudden-contraction loss on the downstream velocity, (1/mu - 1)^2."""
    return k_contraction_cc(cc_weisbach(sigma))


def k_refer(k: float, a_own: float, a_ref: float) -> float:
    """A loss coefficient K defined on velocity in area a_own, re-referred to
    the velocity in a_ref: K_ref = K (a_ref / a_own)^2."""
    return k * (a_ref / a_own) ** 2


def dyn(rho: float, v: float) -> float:
    """Dynamic pressure rho v^2 / 2."""
    return 0.5 * rho * v * v


# ---------------------------------------------------------------- a channel
@dataclass
class Channel:
    """One coolant channel (or a bundle of identical channels in parallel).

    w, g: width and gap (m); length L (m); n: number of identical channels;
    k_in, k_out: inlet contraction and outlet expansion loss coefficients
    referred to the channel velocity; k_extra: other losses (same reference)
    alpha: aspect ratio for the friction model; rr: relative roughness."""
    name: str
    w: float
    g: float
    L: float
    n: int = 1
    k_in: float = 0.0
    k_out: float = 0.0
    k_extra: float = 0.0
    model: str = "blasius"
    rr: float = 0.0

    @property
    def area(self) -> float:
        return slot_area(self.w, self.g)

    @property
    def dh(self) -> float:
        return slot_dh(self.w, self.g)

    @property
    def alpha(self) -> float:
        return min(self.w, self.g) / max(self.w, self.g)

    def f(self, v: float, rho: float, mu: float) -> float:
        re = reynolds(rho, v, self.dh, mu)
        return f_channel(re, self.alpha, self.model, rr=self.rr)

    def dp(self, v: float, rho: float, mu: float) -> float:
        """Irreversible pressure loss at velocity v (gravity excluded)."""
        if v <= 0.0:
            return 0.0
        k = self.k_in + self.k_out + self.k_extra + self.f(v, rho, mu) * self.L / self.dh
        return k * dyn(rho, v)

    def velocity(self, dp: float, rho: float, mu: float) -> float:
        """Invert dp(v): fixed point v = sqrt(2 dp / (rho K(v))), where K is
        the total loss coefficient (it changes slowly with v)."""
        if dp <= 0.0:
            return 0.0
        v = 1.0
        for _ in range(100):
            k = self.dp(v, rho, mu) / dyn(rho, v)
            vn = math.sqrt(2.0 * dp / (rho * k))
            if abs(vn - v) < 1e-13 * vn:
                return vn
            v = vn
        raise RuntimeError("channel velocity did not converge")

    def flow(self, dp: float, rho: float, mu: float) -> float:
        """Volumetric flow of all n channels at loss dp (m3/s)."""
        return self.n * self.area * self.velocity(dp, rho, mu)


@dataclass
class Orifice:
    """A fixed-coefficient path: dp = K rho v^2/2 on area a (n in parallel)."""
    name: str
    a: float
    k: float
    n: int = 1

    def flow(self, dp: float, rho: float, mu: float = 0.0) -> float:
        if dp <= 0.0:
            return 0.0
        return self.n * self.a * math.sqrt(2.0 * dp / (rho * self.k))

    def dp(self, v: float, rho: float, mu: float = 0.0) -> float:
        return self.k * dyn(rho, v)


@dataclass
class Path:
    """A flow path made of parallel channels inside one assembly plus series
    fittings (end box, nozzle, grid hole): the fittings carry the path's total
    flow through area a_fit with coefficient k_fit (referred to that area)."""
    name: str
    channels: list
    a_fit: float = 1.0
    k_fit: float = 0.0
    n: int = 1                       # identical assemblies in parallel

    def _inner_flow(self, dp_ch: float, rho: float, mu: float) -> float:
        return sum(c.flow(dp_ch, rho, mu) for c in self.channels)

    def split(self, dp: float, rho: float, mu: float):
        """For a total loss dp across one assembly, find the loss across the
        channels (dp_ch) such that dp = dp_ch + k_fit rho (Q/a_fit)^2/2.
        Returns (Q of one assembly, dp_ch)."""
        if dp <= 0.0:
            return 0.0, 0.0
        lo, hi = 0.0, dp
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            q = self._inner_flow(mid, rho, mu)
            fit = self.k_fit * dyn(rho, q / self.a_fit)
            if mid + fit < dp:
                lo = mid
            else:
                hi = mid
        dpc = 0.5 * (lo + hi)
        return self._inner_flow(dpc, rho, mu), dpc

    def flow(self, dp: float, rho: float, mu: float) -> float:
        return self.n * self.split(dp, rho, mu)[0]


def solve_network(paths, q_total: float, rho: float, mu: float,
                  dp_hi: float = 1.0e6, tol: float = 1e-12):
    """Find the common loss dp such that the parallel paths carry q_total
    (lesson e-network). Bisection on the monotone total flow.
    Returns (dp, [flow of each path], iterations)."""
    lo, hi = 0.0, dp_hi
    while sum(p.flow(hi, rho, mu) for p in paths) < q_total:
        hi *= 2.0
    it = 0
    while hi - lo > tol * hi and it < 300:
        it += 1
        mid = 0.5 * (lo + hi)
        if sum(p.flow(mid, rho, mu) for p in paths) < q_total:
            lo = mid
        else:
            hi = mid
    dp = 0.5 * (lo + hi)
    return dp, [p.flow(dp, rho, mu) for p in paths], it


def split_power_law(r, q_total: float, n: float):
    """Key derivation 1: paths with dp = R_i Q_i^n sharing one dp.
    Q_i = Q R_i^(-1/n) / sum_j R_j^(-1/n); dp = (Q / sum R_j^(-1/n))^n."""
    s = sum(ri ** (-1.0 / n) for ri in r)
    q = [q_total * ri ** (-1.0 / n) / s for ri in r]
    dp = (q_total / s) ** n
    return q, dp


def gap_exponent(b: float) -> float:
    """Friction-only velocity-gap exponent m in v ~ g^m for f ~ Re^-b
    between wide plates (D_h ~ 2g): m = (1 + b) / (2 - b)."""
    return (1.0 + b) / (2.0 - b)


# ---------------------------------------------------------------- slot leakage
def slot_laminar_flow(dp: float, w: float, g: float, L: float, mu: float) -> float:
    """Fully developed laminar flow through a thin slot (w >> g):
    Q = w g^3 dp / (12 mu L) (lesson f-paths, from c-viscosity)."""
    return w * g ** 3 * dp / (12.0 * mu * L)


# ---------------------------------------------------------------- plate mechanics
def flexural_rigidity(e: float, t: float, nu: float) -> float:
    """Plate (cylindrical bending) rigidity D = E t^3 / (12 (1 - nu^2))."""
    return e * t ** 3 / (12.0 * (1.0 - nu ** 2))


def clamped_deflection(x: float, q: float, b: float, d: float) -> float:
    """Clamped-clamped wide plate, uniform pressure q, span b:
    w(x) = q x^2 (b - x)^2 / (24 D)."""
    return q * x ** 2 * (b - x) ** 2 / (24.0 * d)


def clamped_wmax(q: float, b: float, d: float) -> float:
    return q * b ** 4 / (384.0 * d)


def clamped_wmean(q: float, b: float, d: float) -> float:
    return q * b ** 4 / (720.0 * d)


def simply_wmean(q: float, b: float, d: float) -> float:
    """Simply supported edges: mean deflection q b^4 / (120 D)."""
    return q * b ** 4 / (120.0 * d)


def miller_velocity(e: float, t: float, h: float, b: float, rho: float,
                    nu: float, coef: float = 15.0) -> float:
    """Miller (1960) critical velocity, clamped edges:
    V_c^2 = coef E t^3 h / (rho b^4 (1 - nu^2)), coef = 15."""
    return math.sqrt(coef * e * t ** 3 * h / (rho * b ** 4 * (1.0 - nu ** 2)))


# ---------------------------------------------------------------- vibration
BETA1_CLAMPED = 4.730040745      # first root of cos(x) cosh(x) = 1


def beam_root(n: int = 1) -> float:
    """n-th root of cos x cosh x = 1 by bisection (clamped-clamped beam)."""
    brackets = [(4.0, 5.0), (7.5, 8.0), (10.9, 11.1)]
    lo, hi = brackets[n - 1]
    fn = lambda x: math.cos(x) * math.cosh(x) - 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if fn(lo) * fn(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def plate_frequency(d: float, m_area: float, b: float, n: int = 1) -> float:
    """First cylindrical-bending frequency (Hz) of a plate clamped on both
    long edges: f = beta^2 / (2 pi b^2) sqrt(D / m) (m mass per unit area)."""
    beta = beam_root(n)
    return beta ** 2 / (2.0 * math.pi * b ** 2) * math.sqrt(d / m_area)


def shedding_frequency(st: float, v: float, d: float) -> float:
    """Vortex shedding frequency f = St v / d."""
    return st * v / d


def oscillator_gain(r: float, zeta: float) -> float:
    """Dynamic amplification of a damped oscillator at frequency ratio r."""
    return 1.0 / math.sqrt((1.0 - r * r) ** 2 + (2.0 * zeta * r) ** 2)


# ---------------------------------------------------------------- pump
def pump_head(q: float, h0: float, q0: float, a: float) -> float:
    """Teaching pump curve H = h0 (1 - a (q/q0)^2) (pressure rise, Pa)."""
    return h0 * (1.0 - a * (q / q0) ** 2)


def operating_point(h0: float, q0: float, a: float, r_sys: float,
                    dp_static: float = 0.0) -> float:
    """Intersection of the pump curve with dp = dp_static + r_sys q^2."""
    # h0 - h0 a q^2/q0^2 = dp_static + r q^2
    return math.sqrt((h0 - dp_static) / (r_sys + h0 * a / q0 ** 2))


# ---------------------------------------------------- plate in water (A-387)
def clamped_shape(s: float) -> float:
    """First clamped-clamped shape phi(s), 0 <= s <= 1, with mean of phi^2 = 1."""
    b = BETA1_CLAMPED
    r = (math.cosh(b) - math.cos(b)) / (math.sinh(b) - math.sin(b))
    return (math.cosh(b * s) - math.cos(b * s)
            - r * (math.sinh(b * s) - math.sin(b * s)))


@lru_cache(maxsize=4)
def shape_numbers(n: int = 2000, modes: int = 12):
    """Means over the width of the clamped shape phi (normalised so that the
    mean of phi^2 is one): (mean of phi, mean of (w phi')^2,
    cosine coefficients c_j = mean of phi cos(j pi s), j = 0 ... modes)."""
    b = BETA1_CLAMPED
    r = (math.cosh(b) - math.cos(b)) / (math.sinh(b) - math.sin(b))
    xs = [(k + 0.5) / n for k in range(n)]
    ph = [clamped_shape(s) for s in xs]
    dp = [b * (math.sinh(b * s) + math.sin(b * s)
               - r * (math.cosh(b * s) - math.cos(b * s))) for s in xs]
    cs = [sum(p * math.cos(j * math.pi * s) for p, s in zip(ph, xs)) / n
          for j in range(modes + 1)]
    return cs[0], sum(d * d for d in dp) / n, cs


def added_mass_long(rho: float, half: float, g: float) -> float:
    """Added mass per unit area (kg/m2) of the water of ONE channel closed at
    both side plates (lesson h-oscillator): the water can only run along the
    channel to the next node, half = length of one half-wave along the plate.
    m_a = (mean phi)^2 / mean(phi^2) * rho half^2 / (pi^2 g)."""
    return shape_numbers()[0] ** 2 * rho * half ** 2 / (math.pi ** 2 * g)


def added_mass_slot(rho: float, half: float, g: float, w: float) -> float:
    """As added_mass_long, with the cross-flow inside the channel (no flow
    through the side plates): sum over the cosine terms of the shape."""
    k2 = (math.pi / half) ** 2
    cs = shape_numbers()[2]
    s = cs[0] ** 2 / k2
    s += sum(2 * cj ** 2 / (k2 + (j * math.pi / w) ** 2)
             for j, cj in enumerate(cs) if j > 0)
    return rho / g * s


def wet_frequency(d: float, m_area: float, w: float, L: float, g: float,
                  rho: float, n: int, channels: float = 1.0) -> float:
    """Frequency (Hz) of a plate clamped on both long edges, first shape
    across the width, n half-waves over the length L, bending along the plate
    included. channels: 0 = in air, 1 = water of one channel, 2 = of both,
    4 = both channels with the neighbouring plates in opposite phase."""
    half = L / n
    k = math.pi / half
    mean_dphi2 = shape_numbers()[1]
    stiff = d * (BETA1_CLAMPED ** 4 / w ** 4 + 2 * k * k * mean_dphi2 / w ** 2 + k ** 4)
    mass = m_area + (channels * added_mass_slot(rho, half, g, w) if channels else 0.0)
    return math.sqrt(stiff / mass) / (2 * math.pi)


def t_sat_if97(p_bar: float, n: list) -> float:
    """Saturation temperature (C) from the IAPWS-IF97 Region-4 backward
    equation; n = its ten published coefficients."""
    b = (p_bar / 10.0) ** 0.25
    e = b * b + n[2] * b + n[5]
    f = n[0] * b * b + n[3] * b + n[6]
    g = n[1] * b * b + n[4] * b + n[7]
    d = 2.0 * g / (-f - math.sqrt(f * f - 4.0 * e * g))
    return (n[9] + d - math.sqrt((n[9] + d) ** 2 - 4.0 * (n[8] + n[9] * d))) / 2.0 - 273.15
