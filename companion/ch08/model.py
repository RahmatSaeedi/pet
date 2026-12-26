"""Chapter 8 model: slowing down, Fermi age, resonance escape, multigroup.

Pure functions only (no file access). Energies in eV, lengths in cm,
microscopic cross sections in barns, macroscopic in 1/cm, lethargy u = ln(E_ref/E).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import wofz

BARN = 1.0e-24
K_BOLTZ_EV = 8.617333262e-5          # CODATA 2018 (also in ch06 overlay)


# ---------------------------------------------------------------- kinematics
def alpha(A: float) -> float:
    """Smallest E'/E after one elastic collision with a nucleus of mass ratio A."""
    return ((A - 1.0) / (A + 1.0)) ** 2


def xi(A: float) -> float:
    """Average logarithmic energy decrement (isotropic scattering in CM)."""
    if abs(A - 1.0) < 1e-12:
        return 1.0
    a = alpha(A)
    return 1.0 + a * math.log(a) / (1.0 - a)


def max_lethargy_gain(A: float) -> float:
    """epsilon = ln(1/alpha): the largest lethargy gain in one collision."""
    return math.inf if abs(A - 1.0) < 1e-12 else -math.log(alpha(A))


def mu0_lab(A: float) -> float:
    """Mean cosine of the lab scattering angle, 2/(3A)."""
    return 2.0 / (3.0 * A)


def collisions(E0: float, E1: float, xi_: float) -> float:
    """Average number of collisions from E0 down to E1."""
    return math.log(E0 / E1) / xi_


def xi_mixture(macro_s: list[float], xis: list[float]) -> float:
    """xi-bar = sum(xi_j Sigma_s,j) / sum(Sigma_s,j)."""
    return sum(x * s for x, s in zip(xis, macro_s)) / sum(macro_s)


def number_density(rho: float, M: float, NA: float = 6.02214076e23) -> float:
    """Atoms (molecules) per cm3 from density g/cm3 and molar mass g/mol."""
    return rho * NA / M


# ---------------------------------------------------- analytic slowing down
def hydrogen_flux(E: float, S: float, sigma_s: float) -> float:
    """Pure hydrogen, no absorption: phi(E) = S/(Sigma_s E) below the source."""
    return S / (sigma_s * E)


def hydrogen_escape(sig_a, sig_s, u):
    """Exact escape probability in hydrogen: exp(-int Sa/(Sa+Ss) du).

    sig_a, sig_s: arrays on the lethargy grid u (macroscopic)."""
    f = np.asarray(sig_a) / (np.asarray(sig_a) + np.asarray(sig_s))
    return float(np.exp(-np.trapezoid(f, u)))


def slowing_down_time(lam_s: float, xi_: float, E0: float, E1: float,
                      m_c2_MeV: float = 939.56542052) -> float:
    """t = (lambda_s/xi)(2/v1 - 2/v0)/... : time in s to slow from E0 to E1 (eV).

    dt = du/(xi Sigma_s v) with constant Sigma_s gives t = 2 lam_s/xi (1/v1 - 1/v0)."""
    c = 2.99792458e10                  # cm/s
    mc2 = m_c2_MeV * 1e6
    v = lambda E: c * math.sqrt(2.0 * E / mc2)
    return 2.0 * lam_s / xi_ * (1.0 / v(E1) - 1.0 / v(E0))


def speed(E: float, m_c2_MeV: float = 939.56542052) -> float:
    """Neutron speed in cm/s (non-relativistic)."""
    return 2.99792458e10 * math.sqrt(2.0 * E / (m_c2_MeV * 1e6))


# ------------------------------------------------------------- Fermi age
def age(E_hi: float, E_lo: float, D_over_xiSs, n: int = 4000) -> float:
    """tau = int_{E_lo}^{E_hi} D(E)/(xi Sigma_s)(E) dE/E (cm^2).

    D_over_xiSs: function of E (eV) returning D/(xi Sigma_s) in cm^2."""
    u = np.linspace(0.0, math.log(E_hi / E_lo), n + 1)
    E = E_hi * np.exp(-u)
    y = np.array([D_over_xiSs(e) for e in E])
    return float(np.trapezoid(y, u))


def age_constant(sig_s: float, sig_tr: float, xi_sig_s: float, E_hi: float, E_lo: float) -> float:
    """Age with energy-independent constants: ln(E_hi/E_lo)/(3 Sigma_tr xi Sigma_s)."""
    return math.log(E_hi / E_lo) / (3.0 * sig_tr * xi_sig_s)


def age_kernel(r: float, tau: float) -> float:
    """Point-source slowing-down density per source neutron (Gaussian)."""
    return math.exp(-r * r / (4.0 * tau)) / (4.0 * math.pi * tau) ** 1.5


def migration_area(L2: float, tau: float) -> float:
    return L2 + tau


def fast_nonleakage_age(B2: float, tau: float) -> float:
    return math.exp(-B2 * tau)


def fast_nonleakage_group(B2: float, tau: float) -> float:
    return 1.0 / (1.0 + B2 * tau)


def thermal_nonleakage(B2: float, L2: float) -> float:
    return 1.0 / (1.0 + B2 * L2)


def buckling_box(a: float, b: float, c: float) -> float:
    """Geometric buckling of a bare rectangular box (extrapolated sides, cm)."""
    return (math.pi / a) ** 2 + (math.pi / b) ** 2 + (math.pi / c) ** 2


def slab_albedo(D: float, L: float, a: float) -> float:
    """Diffusion albedo of a non-multiplying slab of thickness a (vacuum behind)."""
    t = 2.0 * D / L / math.tanh(a / L)
    return (1.0 - t) / (1.0 + t)


# -------------------------------------------------------------- resonances
def doppler_width(E0: float, A: float, T: float) -> float:
    """Delta = sqrt(4 E0 k T / A) in eV."""
    return math.sqrt(4.0 * E0 * K_BOLTZ_EV * T / A)


def psi_chi(x, zeta):
    """Doppler-broadened line shapes psi(x, zeta) and chi(x, zeta).

    zeta = Gamma/Delta; zeta -> inf gives 1/(1+x^2) and x/(1+x^2)."""
    x = np.asarray(x, dtype=float)
    if zeta is None or math.isinf(zeta):
        d = 1.0 + x * x
        return 1.0 / d, x / d
    z = (x + 1j) * zeta / 2.0
    w = wofz(z)
    fac = zeta * math.sqrt(math.pi) / 2.0
    return fac * w.real, fac * w.imag


def lambda_bar2(E: float, A: float) -> float:
    """Reduced de Broglie wavelength squared in barns (CM system)."""
    k = 2.196771e-3 * A / (A + 1.0) * math.sqrt(E)       # 1/(1e-12 cm)
    return 1.0 / (k * k)                                   # (1e-12 cm)^2 = b


def peak_sigma0(E0: float, Gn: float, Gg: float, A: float, g: float = 1.0) -> float:
    """sigma_0 = 4 pi lambda-bar^2 g Gn/Gamma at the resonance peak (barns)."""
    return 4.0 * math.pi * lambda_bar2(E0, A) * g * Gn / (Gn + Gg)


def slbw(E, res, A: float, R_fm: float, T: float | None):
    """Single-level Breit-Wigner capture and elastic cross sections (barns).

    res: rows [E0, Gn, Gg] (s-wave, g = 1). R_fm: scattering radius in fm.
    T = None or 0 gives the 0 K shapes. 1/sqrt(E) factor kept on capture."""
    E = np.asarray(E, dtype=float)
    R = R_fm * 1e-1                                        # 1e-12 cm
    sig_p = 4.0 * math.pi * R * R
    cap = np.zeros_like(E)
    el = np.full_like(E, sig_p)
    for E0, Gn, Gg in res:
        if E0 <= 0:
            continue
        G = Gn + Gg
        s0 = peak_sigma0(E0, Gn, Gg, A)
        x = 2.0 * (E - E0) / G
        zeta = None if not T else G / doppler_width(E0, A, T)
        psi, chi = psi_chi(x, zeta)
        cap += s0 * (Gg / G) * np.sqrt(E0 / E) * psi
        lb = math.sqrt(lambda_bar2(E0, A))
        el += s0 * (Gn / G) * psi + s0 * (2.0 * R / lb) * chi
    return cap, el, sig_p


def ri_nr_closed(E0, Gn, Gg, A, beta):
    """0 K NR effective resonance integral of one resonance (no interference).

    beta = sigma_p + sigma_d (barns per absorber atom)."""
    s0 = peak_sigma0(E0, Gn, Gg, A)
    return math.pi / 2.0 * s0 * Gg / E0 / math.sqrt(1.0 + s0 / beta)


def ri_wr_closed(E0, Gn, Gg, A, sig_d):
    """0 K WR (NRIA) effective resonance integral of one resonance."""
    s0 = peak_sigma0(E0, Gn, Gg, A)
    sg = s0 * Gg / (Gn + Gg)
    return math.pi / 2.0 * s0 * Gg / E0 / math.sqrt(1.0 + sg / sig_d)


def ri_infinite(E0, Gn, Gg, A):
    """Infinite-dilution resonance integral of one resonance."""
    return math.pi / 2.0 * peak_sigma0(E0, Gn, Gg, A) * Gg / E0


def ri_numeric(E, cap, el, sig_p, sig_d, mode="NR"):
    """Effective resonance integral by quadrature of sigma_g phi over dE/E.

    NR: phi = (sig_p + sig_d)/(sig_t + sig_d); WR: phi = sig_d/(cap + sig_d)."""
    u = np.log(E)
    if mode == "NR":
        phi = (sig_p + sig_d) / (cap + el + sig_d)
    else:
        phi = sig_d / (cap + sig_d)
    return float(abs(np.trapezoid(cap * phi, u)))


def escape_probability(N_abs: float, I_eff: float, xi_sig_p: float) -> float:
    """p = exp(-N_a I_eff / (xi Sigma_p)), N_a in 1/cm3, I in b, xi Sigma_p in 1/cm."""
    return math.exp(-N_abs * I_eff * BARN / xi_sig_p)


# ----------------------------------------------------- ultra-fine solver
def make_mesh(E_top: float, E_bottom: float, segments):
    """Lethargy mesh from E_top down to E_bottom.

    segments: [(E_lower_limit, du), ...] from high to low energy; the last
    limit must be E_bottom. Returns u edges (u = ln(E_top/E))."""
    edges = [0.0]
    for E_lim, du in segments:
        u_lim = math.log(E_top / E_lim)
        n = max(1, int(math.ceil((u_lim - edges[-1]) / du - 1e-9)))
        edges.extend(list(np.linspace(edges[-1], u_lim, n + 1)[1:]))
    return np.array(edges)


def kernel_pars(u, A):
    """Discrete elastic kernel on a lethargy mesh (shared by the solver and
    transfer_matrix): norm, eps, self-scatter fraction, last bin of the
    window (bin centres), and the per-bin normalisation that makes every
    source bin send exactly one neutron somewhere (in the mesh or below it)."""
    u = np.asarray(u, float)
    lo, hi = u[:-1], u[1:]
    du = hi - lo
    mid = 0.5 * (lo + hi)
    n = len(du)
    gain = (np.exp(hi - mid) - np.exp(lo - mid)) / du
    a = alpha(A)
    eps = max_lethargy_gain(A)
    if math.isinf(eps):
        norm = 1.0
        pself = 1.0 - (1.0 - np.exp(-du)) / du
        last = np.full(n, n - 1)
        tail = 0.0
    else:
        norm = 1.0 / (1.0 - a)
        small = (1.0 - (1.0 - np.exp(-du)) / du) / (1.0 - a)
        large = ((du - eps) + (eps - (1.0 - a)) / (1.0 - a)) / du
        pself = np.where(du <= eps, small, large)
        last = np.searchsorted(mid, mid + eps, side="right") - 1
        tail = math.exp(-eps)
    # fraction sent into bins k+1..last (window) and below the mesh
    inside = norm * gain * (np.exp(mid - hi) - np.exp(mid - hi[last]))
    inside = np.where(last > np.arange(n), inside, 0.0)
    top = mid + (eps if not math.isinf(eps) else 1e9)
    reach = (last == n - 1) & (top > hi[-1])
    tail_out = np.maximum(0.0, norm * (gain * np.exp(mid - hi[-1]) - tail))
    below = np.where(reach, tail_out, 0.0)
    total = pself + inside + below
    return dict(norm=norm, eps=eps, pself=pself / total, last=last,
                scale=1.0 / total, below=below / total, gain=gain)


def slowing_down(u, scatterers, sig_a, source):
    """Infinite homogeneous medium, elastic isotropic-CM scattering.

    u        : lethargy edges (n+1), increasing (energy decreasing)
    scatterers: list of (A, Sigma_s array of n bins) - macroscopic
    sig_a    : macroscopic absorption per bin (n)
    source   : neutrons born per bin per unit time (n)
    Returns phi (per unit lethargy, per bin), q at the n+1 edges (q[0] = 0),
    and the collision-rate arrays per scatterer (for transfer matrices).
    Bin-to-bin transfer of the exponential kernel is integrated exactly for
    a flat collision density in each bin; the window edge u - eps is taken
    at bin centres."""
    u = np.asarray(u, dtype=float)
    n = len(u) - 1
    lo, hi = u[:-1], u[1:]
    du = hi - lo
    mid = 0.5 * (lo + hi)
    # exponential factors, shifted to avoid overflow
    elo, ehi = np.exp(-lo), np.exp(-hi)
    gain = (np.exp(hi - mid) - np.exp(lo - mid)) / du     # times e^{mid}
    sig_t = np.array(sig_a, dtype=float).copy()
    for _, s in scatterers:
        sig_t += s
    pars = []
    for A, s in scatterers:
        kp = kernel_pars(u, A)
        pars.append((np.asarray(s, float), kp["eps"], kp["norm"], kp["pself"], kp["scale"]))
    phi = np.zeros(n)
    rate = [np.zeros(n) for _ in scatterers]
    # running windowed sums: sum_k F_k gain_k e^{mid_k} (e^{-u_lo,i} - e^{-u_hi,i})
    # computed as e^{mid_k - lo_i}(1 - e^{-du_i}) to stay in range
    run = [0.0] * len(scatterers)
    start = [0] * len(scatterers)
    ref = [0.0] * len(scatterers)          # reference lethargy of each running sum
    src = np.asarray(source, float)
    mid_l, lo_l, du_l = mid.tolist(), lo.tolist(), du.tolist()
    for i in range(n):
        inflow = 0.0
        for j, (s, eps, norm, pself, scale) in enumerate(pars):
            # drop bins that left the window
            if not math.isinf(eps):
                while start[j] < i and mid_l[i] - mid_l[start[j]] > eps:
                    k = start[j]
                    run[j] -= rate[j][k] * scale[k] * gain[k] * math.exp(mid_l[k] - ref[j])
                    start[j] += 1
            # rescale the running sum to the current bin to avoid overflow
            if mid_l[i] - ref[j] > 30.0:
                run[j] *= math.exp(ref[j] - mid_l[i])
                ref[j] = mid_l[i]
            inflow += norm * run[j] * math.exp(ref[j] - lo_l[i]) * (1.0 - math.exp(-du_l[i]))
        denom = du_l[i] * sig_t[i]
        for j, (s, eps, norm, pself, scale) in enumerate(pars):
            denom -= du_l[i] * s[i] * pself[i]
        phi[i] = (src[i] + inflow) / denom
        for j, (s, eps, norm, pself, scale) in enumerate(pars):
            rate[j][i] = s[i] * phi[i] * du_l[i]
            run[j] += rate[j][i] * scale[i] * gain[i] * math.exp(mid_l[i] - ref[j])
    absorbed = np.asarray(sig_a, float) * phi * du
    q = np.concatenate([[0.0], np.cumsum(src - absorbed)])
    return phi, q, rate


def transfer_matrix(u, scatterers, rate, group_of_bin, n_groups):
    """Group-to-group scattering rates from an ultra-fine solution.

    Uses the same discrete kernel as slowing_down (kernel_pars), so the
    group balance of the fine solution holds exactly. Returns M[g, g'] =
    scattering rate from group g into group g' (self-scatter included) and,
    in column n_groups, the rate that leaves the mesh (the thermal source)."""
    u = np.asarray(u, float)
    lo, hi = u[:-1], u[1:]
    mid = 0.5 * (lo + hi)
    n = len(lo)
    gfirst = np.array([np.where(group_of_bin == g)[0][0] for g in range(n_groups)])
    glast = np.array([np.where(group_of_bin == g)[0][-1] for g in range(n_groups)])
    M = np.zeros((n_groups, n_groups + 1))
    for (A, _), r in zip(scatterers, rate):
        kp = kernel_pars(u, A)
        w = r * kp["scale"]
        for gp in range(n_groups):
            first_i = np.maximum(np.arange(n) + 1, gfirst[gp])
            last_i = np.minimum(kp["last"], glast[gp])
            ok = last_i >= first_i
            fi = np.where(ok, first_i, 0)
            la = np.where(ok, last_i, 0)
            frac = np.where(ok, kp["norm"] * kp["gain"] *
                            (np.exp(mid - lo[fi]) - np.exp(mid - hi[la])), 0.0)
            col = w * frac + np.where(group_of_bin == gp, r * kp["pself"], 0.0)
            np.add.at(M[:, gp], group_of_bin, col)
        np.add.at(M[:, n_groups], group_of_bin, r * kp["below"])
    return M


# ------------------------------------------------------------ multigroup
def collapse(phi_fine, const_fine, groups_map):
    """Flux-weighted collapse of fine-group constants.

    phi_fine: fine-group fluxes (integrated over each group);
    const_fine: dict name -> array of fine-group macroscopic constants;
    groups_map: list of lists of fine-group indices for each broad group.
    Returns broad fluxes and dict of broad constants."""
    phi_fine = np.asarray(phi_fine, float)
    out = {k: [] for k in const_fine}
    flux = []
    for idx in groups_map:
        f = phi_fine[idx]
        flux.append(float(f.sum()))
        for k, v in const_fine.items():
            out[k].append(float(np.dot(np.asarray(v)[idx], f) / f.sum()))
    return np.array(flux), {k: np.array(v) for k, v in out.items()}


def collapse_transfer(phi_fine, S_fine, groups_map):
    """Collapse a fine scattering matrix S[g, g'] (macroscopic) with fluxes."""
    G = len(groups_map)
    S = np.zeros((G, G))
    phi_fine = np.asarray(phi_fine, float)
    for I, gi in enumerate(groups_map):
        fI = phi_fine[gi].sum()
        for J, gj in enumerate(groups_map):
            S[I, J] = float(np.sum(S_fine[np.ix_(gi, gj)] * phi_fine[gi][:, None]) / fI)
    return S


def infinite_medium(sig_t, sig_s, nu_sig_f, chi):
    """k-infinity and spectrum of the multigroup infinite-medium problem.

    sig_s[g, g'] is the transfer g -> g' (macroscopic). Solves
    (diag(sig_t) - S^T) phi = chi (nu Sf . phi) with nu Sf . phi = 1."""
    T = np.diag(sig_t) - np.asarray(sig_s).T
    phi = np.linalg.solve(T, np.asarray(chi, float))
    k = float(np.dot(nu_sig_f, phi))
    return k, phi / k


def power_iteration(sig_t, sig_s, nu_sig_f, chi, tol=1e-10, max_it=500):
    """Same problem by fission-source (power) iteration; returns k, phi, history."""
    T = np.diag(sig_t) - np.asarray(sig_s).T
    phi = np.ones(len(sig_t))
    k = 1.0
    hist = []
    for it in range(max_it):
        src = np.asarray(chi) * np.dot(nu_sig_f, phi) / k
        new = np.linalg.solve(T, src)
        k_new = k * np.dot(nu_sig_f, new) / np.dot(nu_sig_f, phi)
        hist.append(k_new)
        phi = new
        if abs(k_new - k) < tol:
            k = k_new
            break
        k = k_new
    return k, phi / np.dot(nu_sig_f, phi), hist


def k_with_buckling(sig_t, sig_s, nu_sig_f, chi, D, B2):
    """Multigroup k for a bare core of buckling B2 (diffusion leakage D_g B2)."""
    return infinite_medium(np.asarray(sig_t) + np.asarray(D) * B2, sig_s, nu_sig_f, chi)


# -------------------------------------------------------- Monte Carlo
def mc_slowing_down(rng, n, E_src_sampler, nuclides, E_cut, max_coll=100000):
    """Track n neutrons from a point source to energy E_cut in an infinite medium.

    nuclides: list of (A, sigma_s(E) macroscopic function vectorised).
    Isotropic scattering in the CM frame, free stationary targets, no
    absorption. Returns r^2 at E_cut (cm^2) and the number of collisions."""
    E = E_src_sampler(rng, n)
    pos = np.zeros((n, 3))
    w = rng.normal(size=(n, 3))
    w /= np.linalg.norm(w, axis=1)[:, None]
    alive = E > E_cut
    ncol = np.zeros(n, int)
    r2 = np.zeros(n)
    for _ in range(max_coll):
        idx = np.where(alive)[0]
        if idx.size == 0:
            break
        Ei = E[idx]
        sig = np.array([f(Ei) for _, f in nuclides])          # (nuc, m)
        st = sig.sum(axis=0)
        d = -np.log(rng.random(idx.size)) / st
        pos[idx] += w[idx] * d[:, None]
        # choose nuclide
        cum = np.cumsum(sig, axis=0) / st
        xr = rng.random(idx.size)
        which = (xr[None, :] > cum).sum(axis=0)
        A = np.array([a for a, _ in nuclides])[which]
        mu_c = 2.0 * rng.random(idx.size) - 1.0
        a_ = ((A - 1) / (A + 1)) ** 2
        Enew = Ei * ((1 + a_) + (1 - a_) * mu_c) / 2.0
        mu_l = (1 + A * mu_c) / np.sqrt(A * A + 2 * A * mu_c + 1)
        w[idx] = rotate(w[idx], mu_l, rng)
        E[idx] = Enew
        ncol[idx] += 1
        done = Enew <= E_cut
        r2[idx[done]] = np.sum(pos[idx[done]] ** 2, axis=1)
        alive[idx[done]] = False
    return r2, ncol


def rotate(w, mu, rng):
    """New direction at lab cosine mu to w with a uniform azimuth."""
    phi = 2.0 * math.pi * rng.random(len(mu))
    s = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
    u, v, z = w[:, 0], w[:, 1], w[:, 2]
    den = np.sqrt(np.maximum(1e-12, 1.0 - z * z))
    nu = mu * u + s * (u * z * np.cos(phi) - v * np.sin(phi)) / den
    nv = mu * v + s * (v * z * np.cos(phi) + u * np.sin(phi)) / den
    nz = mu * z - s * den * np.cos(phi)
    out = np.stack([nu, nv, nz], axis=1)
    near = np.abs(z) > 0.99999
    if near.any():
        out[near, 0] = s[near] * np.cos(phi[near])
        out[near, 1] = s[near] * np.sin(phi[near])
        out[near, 2] = mu[near] * np.sign(z[near])
    return out / np.linalg.norm(out, axis=1)[:, None]


# ------------------------------------------------- v4 lesson helpers
def energy_ratio(mu_c, A: float):
    """E'/E after an elastic collision with CM cosine mu_c."""
    a = alpha(A)
    return ((1.0 + a) + (1.0 - a) * np.asarray(mu_c, float)) / 2.0


def mean_energy_ratio(A: float) -> float:
    """<E'/E> = (1 + alpha)/2 for isotropic CM scattering."""
    return (1.0 + alpha(A)) / 2.0


def mc_collision(A: float, n: int, rng) -> dict:
    """Monte Carlo check of one collision: mean E'/E, mean ln(E/E') and the
    shares of E'/E in four equal parts of [alpha, 1]."""
    r = energy_ratio(2.0 * rng.random(n) - 1.0, A)
    a = alpha(A)
    edges = np.linspace(a, 1.0, 5)
    share = np.histogram(r, bins=edges)[0] / n
    return {"mean_ratio": float(r.mean()),
            "mean_log": float(-np.log(r).mean()), "shares": share}


def mc_hydrogen_chain(n_coll: int, n: int, rng) -> dict:
    """n_coll collisions on hydrogen from E = 1: mean E and exp(mean ln E)."""
    r = rng.random((n, n_coll))                  # E'/E uniform on (0, 1) for A = 1
    lnE = np.log(r).sum(axis=1)
    return {"mean_E": float(np.exp(lnE).mean()), "geo_E": float(np.exp(lnE.mean())),
            "median_E": float(np.exp(np.median(lnE)))}


def q_from_flux(A: float, E: float, phi, sig_s, n: int = 20001) -> float:
    """Slowing-down density at E from the flux per unit energy phi(E') and
    Sigma_s(E'): q = int_E^{E/alpha} Sigma_s phi (E - alpha E')/((1-alpha)E') dE'."""
    a = alpha(A)
    top = E / a if a > 0 else 1e3 * E
    Ep = np.geomspace(E, top, n)
    f = sig_s(Ep) * phi(Ep) * (E - a * Ep) / ((1.0 - a) * Ep)
    return float(np.trapezoid(f, Ep))


def two_group_k(c: dict, B2: float = 0.0) -> float:
    """Two-group k for buckling B2 (all fission neutrons born fast).

    c: D1, D2, Sa1, Sa2, nuSf1, nuSf2, S12 (1/cm, cm)."""
    r1 = c["Sa1"] + c["S12"] + c["D1"] * B2
    r2 = c["Sa2"] + c["D2"] * B2
    return c["nuSf1"] / r1 + c["nuSf2"] * c["S12"] / (r1 * r2)


def two_group_slab(c: dict, width: float, n: int, tol: float = 1e-9, max_it: int = 400):
    """Bare slab (zero flux at +-width/2), two groups, cell-centred finite
    differences, fission-source (power) iteration from a flat guess.
    Returns k, the list of k estimates and the two flux shapes."""
    h = width / n

    def matrix(D, S):
        M = np.zeros((n, n))
        for i in range(n):
            M[i, i] = 2.0 * D / h ** 2 + S
            if i > 0:
                M[i, i - 1] = -D / h ** 2
            if i < n - 1:
                M[i, i + 1] = -D / h ** 2
        M[0, 0] += D / h ** 2          # ghost cell phi_0 = -phi_1 (zero at edge)
        M[-1, -1] += D / h ** 2
        return M
    A1 = matrix(c["D1"], c["Sa1"] + c["S12"])
    A2 = matrix(c["D2"], c["Sa2"])
    p1, p2 = np.ones(n), np.ones(n)
    k = 1.0
    hist = []
    F = c["nuSf1"] * p1 + c["nuSf2"] * p2
    for _ in range(max_it):
        p1 = np.linalg.solve(A1, F / k)
        p2 = np.linalg.solve(A2, c["S12"] * p1)
        Fn = c["nuSf1"] * p1 + c["nuSf2"] * p2
        k_new = k * Fn.sum() / F.sum()
        hist.append(k_new)
        F = Fn
        if abs(k_new - k) < tol:
            k = k_new
            break
        k = k_new
    return k, hist, p1, p2
