"""Chapter 9 model: neutron multiplication, lattice physics, homogenization.

Pure functions only (no file or data access). Number densities are in
1e24 atoms/cm3, microscopic cross sections in barns, so N*sigma is in 1/cm.
Lengths in cm, energies in eV, temperatures in K.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import erf, expn, wofz

NA24 = 0.602214076          # Avogadro's number / 1e24


# ----------------------------------------------------------- composition
def atomic_mass(a_mass: int, mass_excess_mev: float, u_mev: float) -> float:
    """Atomic mass in u (g/mol) from the mass number and the mass excess."""
    return a_mass + mass_excess_mev / u_mev


def meat_volume(n_plates: int, thick: float, width: float, height: float) -> float:
    """Fuel-meat volume of one element, cm3."""
    return n_plates * thick * width * height


def meat_densities(m235: float, enr: float, u_wt: float, v_meat: float,
                   m5: float, m8: float, m_al: float) -> dict:
    """Atom densities of a U-Al meat from the U-235 mass per element (g),
    the enrichment (weight fraction), the uranium weight fraction of the
    meat, and the meat volume (cm3). Only U-235, U-238 and Al."""
    mu = m235 / enr
    mal = mu * (1.0 - u_wt) / u_wt
    return {"N5": m235 / m5 * NA24 / v_meat,
            "N8": (mu - m235) / m8 * NA24 / v_meat,
            "NAl": mal / m_al * NA24 / v_meat,
            "rho_U": mu / v_meat,
            "rho_meat": (mu + mal) / v_meat}


def enrichment_wt(n5: float, n8: float, m5: float, m8: float) -> float:
    return n5 * m5 / (n5 * m5 + n8 * m8)


def uranium_density(n5: float, n8: float, m5: float, m8: float) -> float:
    """g U per cm3 of meat."""
    return (n5 * m5 + n8 * m8) / NA24


# ----------------------------------------------------------- thermal
def maxwell_1v_factor(t_k: float, t0_k: float = 293.6) -> float:
    """<sigma> / sigma(2200 m/s) for a 1/v absorber in a Maxwellian flux."""
    return math.sqrt(math.pi) / 2.0 * math.sqrt(t0_k / t_k)


def free_gas_spectrum(kT: float, sig_free: float, n_h: float, sigma_a, e_cut: float,
                      n_mesh: int = 240, e_min: float = 1.0e-4):
    """Flux per unit energy below e_cut (eV) in a homogeneous medium moderated by
    hydrogen. sigma_a(E) is the macroscopic absorption (1/cm) on the mesh.
    Scattering kernel of a free proton gas (A = 1) at temperature T:
      N s0/E  erf(sqrt(E'/kT))                    for E' < E,
      N s0/E  exp((E - E')/kT) erf(sqrt(E/kT))    for E' > E;
    source: first collisions of a 1/E flux above e_cut that end below it.
    Returns (E, dE, phi); phi = 1/E just above e_cut sets the scale."""
    ed = np.exp(np.linspace(math.log(e_min), math.log(e_cut), n_mesh + 1))
    e, de = np.sqrt(ed[1:] * ed[:-1]), np.diff(ed)
    root = np.sqrt(e / kT)
    ei, ej = np.meshgrid(e, e, indexing="ij")
    k = np.where(ej <= ei, erf(np.sqrt(ej / kT)),
                 np.exp((ei - ej) / kT) * erf(np.sqrt(ei / kT))) * sig_free / ei
    a = np.diag(sigma_a(e) + n_h * free_gas_scatter(e, kT, sig_free)) - n_h * k.T * de
    phi = np.linalg.solve(a, n_h * sig_free / e_cut * erf(root))
    return e, de, phi


def free_gas_scatter(e, kT: float, sig_free: float):
    """Total scattering cross section of a free proton gas (barns)."""
    x = np.sqrt(np.asarray(e, float) / kT)
    return sig_free * ((1.0 + 0.5 / x ** 2) * erf(x) + np.exp(-x * x) / (x * math.sqrt(math.pi)))


def flux_average(de, phi, s) -> float:
    return float(np.sum(s * phi * de) / np.sum(phi * de))


def interp_loglog(x, xs, ys):
    return np.exp(np.interp(np.log(x), np.log(xs), np.log(ys)))


def eta_mix(nu: float, n5: float, sf5: float, sa5: float,
            n8: float, sa8: float) -> float:
    """Neutrons per thermal neutron absorbed in the uranium."""
    return nu * n5 * sf5 / (n5 * sa5 + n8 * sa8)


def ratio_n8_n5(enr: float, m5: float, m8: float) -> float:
    """Atom ratio U-238/U-235 for a weight enrichment."""
    return (1.0 - enr) / enr * m5 / m8


def f_flat(sa_fuel_t: float, sa_t_others: list[float]) -> float:
    """Thermal utilization with a flat flux: (Sigma_a t) of the fuel over
    the sum (all regions; the fuel term first)."""
    return sa_fuel_t / (sa_fuel_t + sum(sa_t_others))


def disadvantage_slab(a: float, sa_f: float, d_f: float, t: float,
                      sa_m: float, d_m: float) -> dict:
    """One-group diffusion, two-region slab cell (fuel half-width a,
    moderator width t), flat source in the moderator, zero current at the
    cell centre and edge (eq-ch09-zeta). Returns F, E, zeta and 1/f."""
    kf = math.sqrt(sa_f / d_f)
    km = math.sqrt(sa_m / d_m)
    F = kf * a / math.tanh(kf * a)
    E = km * t / math.tanh(km * t)
    R = sa_f * a / (sa_m * t)
    zeta = F + R * (E - 1.0)
    return {"F": F, "E": E, "R": R, "zeta": zeta, "inv_f": 1.0 + zeta / R}


# ----------------------------------------------------------- slab diffusion (FD)
def slab_diffusion_fd(widths, d, sa, q, n_sub):
    """One-group diffusion in a half cell [0, b] with zero current at both
    ends (finite volumes, harmonic-mean interface D). widths, d, sa, q and
    n_sub are per region. Returns (x centres, flux, region index)."""
    xs, dd, aa, qq, reg = [], [], [], [], []
    x0 = 0.0
    for r, (w, dr, ar, qr, n) in enumerate(zip(widths, d, sa, q, n_sub)):
        h = w / n
        for k in range(n):
            xs.append(x0 + (k + 0.5) * h)
            dd.append(dr); aa.append(ar); qq.append(qr); reg.append(r)
        x0 += w
    xs = np.array(xs)
    h = np.array([widths[r] / n_sub[r] for r in reg])
    m = len(xs)
    A = np.zeros((m, m))
    b = np.array(qq) * h
    for i in range(m):
        A[i, i] += aa[i] * h[i]
        for j in (i - 1, i + 1):
            if 0 <= j < m:
                c = 2.0 / (h[i] / dd[i] + h[j] / dd[j])
                A[i, i] += c
                A[i, j] -= c
    phi = np.linalg.solve(A, b)
    return xs, phi, np.array(reg), h


# ----------------------------------------------------------- slab collision probabilities
def e3(x):
    return expn(3, x)


def p_escape_slab(tau):
    """First-flight escape probability from a slab of optical thickness tau
    (uniform isotropic source, both faces)."""
    tau = np.asarray(tau, dtype=float)
    return (0.5 - e3(tau)) / tau


def _unfold(order_right, tau_sub, start, periods):
    """Sequence of (index, tau) met when travelling away from subregion
    `start` through a reflected (mirror-periodic) half cell."""
    n = len(tau_sub)
    seq = []
    # first the rest of the half cell in this direction, then mirrored copies
    if order_right:
        seq += list(range(start + 1, n))
        tail = [list(range(n - 1, -1, -1)), list(range(n))]
    else:
        seq += list(range(start - 1, -1, -1))
        tail = [list(range(n)), list(range(n - 1, -1, -1))]
    for k in range(periods):
        seq += tail[k % 2]
    return np.array(seq, dtype=int)


def slab_cp_matrix(tau_sub, periods: int = 200) -> np.ndarray:
    """P[j, i]: probability that a neutron born uniformly and isotropically
    in subregion j of a half cell with reflecting ends has its next
    collision in subregion i (all mirror images summed)."""
    tau = np.asarray(tau_sub, dtype=float)
    n = len(tau)
    P = np.zeros((n, n))
    for j in range(n):
        P[j, j] += 1.0 - p_escape_slab(tau[j])
        for right in (True, False):
            seq = _unfold(right, tau, j, periods)
            ti = tau[seq]
            d = np.concatenate(([0.0], np.cumsum(ti)[:-1]))
            tj = tau[j]
            term = (e3(d) - e3(d + ti) - e3(d + tj) + e3(d + ti + tj)) / (2.0 * tj)
            np.add.at(P[j], seq, term)
    return P


def slab_cp_flux(widths, sig_t, sig_s, q, n_sub, periods: int = 200):
    """One-group flat-flux collision-probability solution of a half cell.
    Returns (x centres, flux, region index, sub widths)."""
    w_sub, st, ss, qq, reg, xs = [], [], [], [], [], []
    x0 = 0.0
    for r, (w, t, s, qr, n) in enumerate(zip(widths, sig_t, sig_s, q, n_sub)):
        h = w / n
        for k in range(n):
            w_sub.append(h); st.append(t); ss.append(s); qq.append(qr)
            reg.append(r); xs.append(x0 + (k + 0.5) * h)
        x0 += w
    w_sub, st, ss, qq = map(np.array, (w_sub, st, ss, qq))
    P = slab_cp_matrix(st * w_sub, periods)
    m = len(st)
    # Sigma_t,i V_i phi_i = sum_j V_j (Sigma_s,j phi_j + q_j) P_ji
    A = np.diag(st * w_sub) - (P * (w_sub * ss)[:, None]).T
    b = P.T @ (w_sub * qq)
    phi = np.linalg.solve(A, b)
    return np.array(xs), phi, np.array(reg), w_sub, P


def region_average(phi, reg, w_sub, r):
    m = reg == r
    return float(np.sum(phi[m] * w_sub[m]) / np.sum(w_sub[m]))


# ----------------------------------------------------------- slowing down
def xi(awr: float) -> float:
    """Average logarithmic energy decrement for elastic scattering."""
    if awr < 1.0 + 1e-9:
        alpha = ((awr - 1.0) / (awr + 1.0)) ** 2
        return 1.0 if alpha < 1e-300 else 1.0 + alpha * math.log(alpha) / (1.0 - alpha)
    alpha = ((awr - 1.0) / (awr + 1.0)) ** 2
    return 1.0 + alpha * math.log(alpha) / (1.0 - alpha)


def resonance_escape(n_abs_v_f: float, i_eff: float, xi_sig_v: float) -> float:
    """p = exp(-N V_F I / sum(xi Sigma_p V)) (NR, lethargy-independent)."""
    return math.exp(-n_abs_v_f * i_eff / xi_sig_v)


# ----------------------------------------------------------- resonances
def four_pi_lambda2(e_ev: float, awr: float, hbarc_mevfm: float, mn_mev: float) -> float:
    """4 pi lambda-bar^2 in barns at lab energy e_ev (reduced-mass form)."""
    c = hbarc_mevfm ** 2 / (2.0 * mn_mev) * 1e6 / 100.0      # eV barn
    return 4.0 * math.pi * c / e_ev * ((awr + 1.0) / awr) ** 2


def doppler_width(e0: float, t_k: float, awr: float, kb_ev: float) -> float:
    return math.sqrt(4.0 * e0 * kb_ev * t_k / awr)


def psi(x, xi_):
    """Doppler-broadened symmetric line shape psi(x, xi), x = 2(E-E0)/Gamma,
    xi = Gamma/Delta; psi -> 1/(1+x^2) as xi -> infinity (0 K)."""
    x = np.asarray(x, dtype=float)
    if xi_ > 1e4:
        return 1.0 / (1.0 + x * x)
    z = (xi_ * x + 1j * xi_) / 2.0
    return xi_ * math.sqrt(math.pi) / 2.0 * wofz(z).real


def x_grid(npts: int, half_range: float) -> np.ndarray:
    """Symmetric sinh-spaced grid in x, dense at the line centre."""
    u = np.linspace(-np.arcsinh(half_range), np.arcsinh(half_range), 2 * npts + 1)
    return np.sinh(u)


def resonance_table(rows, awr, t_k, hbarc, mn, kb, e_max=1.0e3):
    """Per positive-energy resonance below e_max: E0, sigma0 (b), Gamma,
    Gamma_gamma, xi = Gamma/Delta."""
    out = []
    for e0, j, gn, gg in rows:
        if e0 <= 0.0 or e0 > e_max:
            continue
        g = (2.0 * j + 1.0) / 2.0               # target spin 0
        gam = gn + gg
        s0 = four_pi_lambda2(e0, awr, hbarc, mn) * g * gn / gam
        dlt = doppler_width(e0, t_k, awr, kb)
        out.append((e0, s0, gam, gg, gam / dlt if dlt > 0 else 1e9))
    return out


def i_one_over_v(sigma_g0: float, e_cut: float, e0: float = 0.0253) -> float:
    """Resonance-integral contribution of a 1/v capture tail above e_cut."""
    return 2.0 * sigma_g0 * math.sqrt(e0 / e_cut)


def i_res_homogeneous(table, sigma_b: float, sigma_p: float, npts: int = 400,
                      half_range: float = 60.0, mode: str = "NR") -> float:
    """Effective resonance integral (resonances only, barns) of an absorber
    diluted by sigma_b barns of background scattering per absorber atom.
    NR: flux = (sp + sb)/(sp + s_r(E) + sb); WR: absorber scattering
    dropped, flux = sb/(s_g(E) + sb)."""
    x = x_grid(npts, half_range)
    tot = 0.0
    for e0, s0, gam, gg, xi_ in table:
        ps = psi(x, xi_)
        sg = s0 * gg / gam * ps
        if mode == "NR":
            w = (sigma_p + sigma_b) / (sigma_p + s0 * ps + sigma_b)
            beta = (sigma_p + sigma_b) / s0
            tail_scale = s0 * gg / gam
        else:
            w = sigma_b / (sg + sigma_b)
            beta = sigma_b / (s0 * gg / gam)
            tail_scale = s0 * gg / gam
        core = np.trapezoid(sg * w, x)
        # Lorentzian wings beyond the grid: int psi/(psi+beta) ~ (pi/2 - atan(X sqrt(beta)))/sqrt(beta)
        sb = math.sqrt(beta) if beta > 0 else 1e-30
        tail = 2.0 * (math.pi / 2.0 - math.atan(half_range * sb)) / sb * tail_scale * beta
        tail = min(tail, 2.0 * (math.pi / 2.0 - math.atan(half_range)) * tail_scale)
        tot += (core + tail) * gam / (2.0 * e0)
    return tot


def p_ff_slab_lattice(tau_f, tau_m, n_img: int = 120):
    """First-flight collision probability fuel -> fuel in an infinite array
    of fuel slabs (optical thickness tau_f) separated by moderator slabs
    (tau_m, purely scattering): self term plus all images on both sides."""
    tau_f = np.asarray(tau_f, dtype=float)
    p = 1.0 - p_escape_slab(tau_f)
    for n in range(1, n_img + 1):
        d = n * tau_m + (n - 1) * tau_f
        p = p + (e3(d) - 2.0 * e3(d + tau_f) + e3(d + 2.0 * tau_f)) / tau_f
    return p


def i_res_slab_exact(table, n8: float, sigp_fuel_other: float, sigma_p8: float,
                     thick_f: float, tau_m: float, npts: int = 400,
                     half_range: float = 60.0) -> float:
    """Effective resonance integral (resonances only) of U-238 in a slab
    lattice, NR in fuel and moderator, flat flux in the fuel slab:
    I = int s_g [(1 - P_FF) + P_FF Sigma_pF/Sigma_tF] dE/E."""
    x = x_grid(npts, half_range)
    tot = 0.0
    sig_pf = sigp_fuel_other + n8 * sigma_p8               # 1/cm
    for e0, s0, gam, gg, xi_ in table:
        ps = psi(x, xi_)
        sg = s0 * gg / gam * ps
        sig_tf = sig_pf + n8 * s0 * ps
        pff = p_ff_slab_lattice(sig_tf * thick_f, tau_m)
        w = (1.0 - pff) + pff * sig_pf / sig_tf
        core = np.trapezoid(sg * w, x)
        tail = 2.0 * (math.pi / 2.0 - math.atan(half_range)) * s0 * gg / gam
        tot += (core + tail) * gam / (2.0 * e0)
    return tot


def dancoff_slab(tau_m: float) -> float:
    """Dancoff factor of an infinite array of black slabs: 2 E3(tau_m)."""
    return 2.0 * float(e3(tau_m))


def sigma_escape(mean_chord: float, dancoff: float, bell: float = 1.0) -> float:
    """Bell-Dancoff escape cross section (1/cm):
    a (1 - C) / (lbar (1 + (a - 1) C))."""
    return bell * (1.0 - dancoff) / (mean_chord * (1.0 + (bell - 1.0) * dancoff))


def interp_log(x, xs, ys):
    return float(np.interp(math.log(x), np.log(xs), ys))


# ----------------------------------------------------------- multiplication
def k_four(eta: float, f: float, p: float, eps: float) -> float:
    return eta * f * p * eps


def k_two_group_bare(g: list, b2: float) -> dict:
    """Bare two-group k_eff with columns D1, D2, Sa1, Sa2, nuSf1, nuSf2,
    S12; also the fast and thermal non-leakage probabilities."""
    d1, d2, a1, a2, f1, f2, s12 = g[:7]
    pf = (a1 + s12) / (a1 + s12 + d1 * b2)
    pt = a2 / (a2 + d2 * b2)
    k = (f1 + f2 * s12 / (a2 + d2 * b2)) / (a1 + s12 + d1 * b2)
    kinf = (f1 + f2 * s12 / a2) / (a1 + s12)
    tau = d1 / (a1 + s12)
    l2 = d2 / a2
    return {"k": k, "kinf": kinf, "P_FNL": pf, "P_TNL": pt, "tau": tau, "L2": l2,
            "M2": tau + l2}


def homogenize(values, phi_avg, vol):
    """Flux-volume weighted average of a region property."""
    v = np.asarray(values); p = np.asarray(phi_avg); w = np.asarray(vol)
    return float(np.sum(v * p * w) / np.sum(p * w))


def rho_from_k(k: float) -> float:
    return (k - 1.0) / k


def linear_fit(xs, ys):
    a, b = np.polyfit(np.asarray(xs, float), np.asarray(ys, float), 1)
    return float(a), float(b)


# ----------------------------------------------------------- Monte Carlo check
def slab_mc_flux(widths, sig_t, sig_s, q, n_hist: int, seed: int, batches: int = 10):
    """Analog one-group Monte Carlo of a half cell with reflecting ends:
    track-length flux per region. Returns (mean, std) of the region fluxes
    over batches (each normalised to a unit cell-average flux)."""
    w = np.asarray(widths, float); st = np.asarray(sig_t, float)
    ss = np.asarray(sig_s, float); qq = np.asarray(q, float)
    edges = np.concatenate(([0.0], np.cumsum(w)))
    b = edges[-1]
    n_reg = len(w)
    rng = np.random.default_rng(seed)
    res = []
    for _ in range(batches):
        n = n_hist // batches
        pr = qq * w / np.sum(qq * w)
        reg = rng.choice(n_reg, size=n, p=pr)
        x = edges[reg] + rng.random(n) * w[reg]
        mu = 2.0 * rng.random(n) - 1.0
        alive = np.ones(n, bool)
        track = np.zeros(n_reg)
        while alive.any():
            idx = np.where(alive)[0]
            xi_, mi = x[idx], mu[idx]
            r = np.clip(np.searchsorted(edges, xi_, side="right") - 1, 0, n_reg - 1)
            s = -np.log(rng.random(len(idx))) / st[r]
            with np.errstate(divide="ignore", invalid="ignore"):
                db = np.where(mi > 0, (edges[r + 1] - xi_) / mi,
                              np.where(mi < 0, (edges[r] - xi_) / mi, np.inf))
            hit = s > db
            d = np.where(hit, db, s)
            np.add.at(track, r, d)
            xn = xi_ + mi * d
            xn = np.where(hit, xn + np.sign(mi) * 1e-12, xn)
            lo, hi = xn < 0, xn > b
            xn = np.where(lo, -xn, xn)
            xn = np.where(hi, 2 * b - xn, xn)
            mi = np.where(lo | hi, -mi, mi)
            col = ~hit
            rc = r[col]
            absorbed = rng.random(col.sum()) > ss[rc] / st[rc]
            mi[col] = 2.0 * rng.random(col.sum()) - 1.0
            x[idx], mu[idx] = xn, mi
            alive[idx[col][absorbed]] = False
        phi = track / w
        res.append(phi / (np.sum(phi * w) / b))
    res = np.array(res)
    return res.mean(axis=0), res.std(axis=0, ddof=1) / math.sqrt(batches)
