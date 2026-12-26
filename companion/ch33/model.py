"""Chapter 33 model: photon and neutron shielding theory, teaching versions.

Everything the lessons compute lives here, so that the lesson programs, the
worked-example programs and the tests share ONE implementation.

  photon data   NIST XCOM partial cross sections (data/nuclear.d/ch33.yml, tag a)
  media         mass fractions + density -> linear coefficients (mixture rule, Ch 2)
  Monte Carlo   photon transport with Klein-Nishina scattering (free electron),
                photoelectric absorption (local), pair production (annihilation
                pair re-born at the site); no coherent scattering, no
                fluorescence, no bremsstrahlung  -- the same physics list the
                ANS-6.4.3 reference calculation states for its mixtures
  estimators    next-event (point detector) for point-source buildup,
                first-crossing plane tally for the broad beam through a slab
  kernels       point, line (Sievert), disk, sphere volume source
  G-P form      geometric-progression buildup (Harima 1986 form)
  neutrons      removal cross section, removal-diffusion plane solution

A teaching code, not a design code (D-072 spirit): see Chapter 33 section
«ابزارهای محاسباتی و صحه‌گذاری» for what it does and does not model.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from homayoun import data  # noqa: E402

ME_C2 = data.constant("me_c2_MeV")
MEV_J = data.constant("e_C") * 1.0e6          # 1 MeV in joule
NA = data.constant("NA_per_mol")
#: 1 MeV cm^2/g times a fluence in cm^-2 gives this many Gy  (J/kg = Gy)
GY_PER_MEV_CM2_G = MEV_J / 1.0e-3


# ---------------------------------------------------------------- data access
def xs_data() -> dict:
    return data.nuclear()["shielding_xs"]


def _elem_table(sym: str) -> np.ndarray:
    rows = xs_data()["elements"][sym]["rows"]
    return np.array(rows, dtype=float)


def _loglog(E, Egrid, y):
    """log-log interpolation of a positive tabulated function (zeros kept 0)."""
    y = np.asarray(y, dtype=float)
    out = np.zeros_like(np.asarray(E, dtype=float))
    ok = y > 0
    if ok.sum() >= 2:
        out = np.exp(np.interp(np.log(E), np.log(Egrid[ok]), np.log(y[ok])))
    return out


def _unique_rows(tab: np.ndarray) -> np.ndarray:
    """Separate duplicated energies (absorption edges): the second row of a
    pair, the value just above the edge, is moved up by a relative 1e-9 so
    that log-log interpolation keeps the jump instead of smoothing it."""
    tab = tab.copy()
    for i in range(1, len(tab)):
        if tab[i, 0] <= tab[i - 1, 0]:
            tab[i, 0] = tab[i - 1, 0] * (1.0 + 1e-9)
    return tab


Z_SYMBOL = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 11: "Na", 12: "Mg", 13: "Al",
            14: "Si", 15: "P", 16: "S", 18: "Ar", 19: "K", 20: "Ca", 22: "Ti",
            26: "Fe", 33: "As", 82: "Pb"}


class Medium:
    """Homogeneous medium from mass fractions {symbol: w} and a density.

    The mixture rule (Chapter 2): mu/rho = sum_i w_i (mu/rho)_i, applied to
    each partial process.  `incoh`, `pe` and `pair` are LINEAR coefficients in
    1/cm on a log-spaced energy grid; coherent scattering is left out (it is
    the physics list of the reference calculations, and it is a few percent of
    mu for lead at 0.5 MeV and below 0.1 percent for concrete at 1 MeV).
    """

    def __init__(self, name: str, mass_fractions: dict[str, float], rho: float,
                 e_min: float = 0.02, e_max: float = 15.0, n: int = 400):
        self.name, self.rho = name, rho
        tot = sum(mass_fractions.values())
        self.w = {k: v / tot for k, v in mass_fractions.items()}
        self.E = np.exp(np.linspace(math.log(e_min), math.log(e_max), n))
        inc = np.zeros(n)
        pe = np.zeros(n)
        pr = np.zeros(n)
        coh = np.zeros(n)
        for sym, w in self.w.items():
            t = _unique_rows(_elem_table(sym))
            Eg = t[:, 0]
            inc += w * _loglog(self.E, Eg, t[:, 2])
            pe += w * _loglog(self.E, Eg, t[:, 3])
            coh += w * _loglog(self.E, Eg, t[:, 1])
            pair = t[:, 4] + t[:, 5]
            pr += w * np.interp(self.E, Eg, pair, left=0.0, right=pair[-1])
        self.incoh, self.pe, self.pair, self.coh = inc * rho, pe * rho, pr * rho, coh * rho
        self.total = self.incoh + self.pe + self.pair
        self.total_with_coh = self.total + self.coh
        self.e_cut = e_min

    # linear coefficients at arbitrary energy (1/cm)
    def mu(self, E, kind: str = "total"):
        arr = getattr(self, kind)
        return np.interp(np.log(E), np.log(self.E), arr)

    def mu_rho(self, E, kind: str = "total"):
        return self.mu(E, kind) / self.rho


def nist_compound(key: str) -> dict:
    return xs_data()["compounds_nist"][key]


def make_medium(key: str) -> Medium:
    """Media used by the chapter.  Mass fractions of concrete, water, air and
    lead glass are NIST Table 2 (Hubbell and Seltzer) read from the overlay."""
    if key == "lead":
        return Medium("lead", {"Pb": 1.0}, 11.35, e_min=0.10)
    if key == "iron":
        return Medium("iron", {"Fe": 1.0}, 7.874)
    if key in ("concrete", "water", "air", "lead_glass"):
        c = nist_compound(key)
        frac = {Z_SYMBOL[z]: w for z, w in c["mass_fraction_by_Z"].items()}
        return Medium(key, frac, c["density_g_cm3"])
    raise KeyError(key)


def nist_table(key: str):
    """(E, mu/rho, mu_en/rho) rows of a NIST compound table (with coherent)."""
    r = np.array(nist_compound(key)["rows"], dtype=float)
    return _unique_rows(r)


def mu_en_rho(key: str, E):
    t = nist_table(key)
    return _loglog(np.asarray(E, dtype=float), t[:, 0], t[:, 2])


def air_kerma_response(E):
    """Fluence-to-air-kerma response k(E) = E (mu_en/rho)_air, MeV cm^2/g."""
    E = np.asarray(E, dtype=float)
    return E * mu_en_rho("air", E)


# ------------------------------------------------------------- Klein-Nishina
def kn_total_per_electron(E):
    """Klein-Nishina total cross section per electron in units of r_e^2."""
    a = np.asarray(E, dtype=float) / ME_C2
    l = np.log1p(2 * a)
    return 2 * math.pi * ((1 + a) / a**2 * (2 * (1 + a) / (1 + 2 * a) - l / a)
                          + l / (2 * a) - (1 + 3 * a) / (1 + 2 * a) ** 2)


def kn_pdf_solid_angle(E, cos_t):
    """Probability per steradian of scattering through cos_t (free electron)."""
    a = np.asarray(E, dtype=float) / ME_C2
    r = 1.0 / (1.0 + a * (1.0 - cos_t))
    dsig = 0.5 * r**2 * (r + 1.0 / r - (1.0 - cos_t**2))
    return dsig / kn_total_per_electron(E)


def kn_sample_cos(E, rng):
    """Exact rejection sampling of the Klein-Nishina polar cosine."""
    E = np.asarray(E, dtype=float)
    a = E / ME_C2
    out = np.empty_like(E)
    todo = np.arange(E.size)
    while todo.size:
        mu = rng.uniform(-1.0, 1.0, todo.size)
        r = 1.0 / (1.0 + a[todo] * (1.0 - mu))
        f = r**2 * (r + 1.0 / r - (1.0 - mu**2)) / 2.0       # <= 1
        acc = rng.uniform(size=todo.size) < f
        out[todo[acc]] = mu[acc]
        todo = todo[~acc]
    return out


def _rotate(d, cos_t, rng):
    """New unit vectors after scattering through polar cosine cos_t, uniform azimuth."""
    sin_t = np.sqrt(np.maximum(0.0, 1.0 - cos_t**2))
    phi = rng.uniform(0.0, 2 * math.pi, cos_t.size)
    ux, uy, uz = d[:, 0], d[:, 1], d[:, 2]
    s = np.sqrt(np.maximum(1e-30, 1.0 - uz**2))
    cp, sp = np.cos(phi), np.sin(phi)
    near = s < 1e-8
    nx = np.where(near, sin_t * cp, (ux * uz * sin_t * cp - uy * sin_t * sp) / s + ux * cos_t)
    ny = np.where(near, sin_t * sp, (uy * uz * sin_t * cp + ux * sin_t * sp) / s + uy * cos_t)
    nz = np.where(near, np.sign(uz) * cos_t, -s * sin_t * cp + uz * cos_t)
    out = np.stack([nx, ny, nz], axis=1)
    return out / np.linalg.norm(out, axis=1)[:, None]


def _iso(n, rng):
    c = rng.uniform(-1.0, 1.0, n)
    ph = rng.uniform(0.0, 2 * math.pi, n)
    s = np.sqrt(1 - c**2)
    return np.stack([s * np.cos(ph), s * np.sin(ph), c], axis=1)


# ------------------------------------------------------ MC: point source (NEE)
def point_buildup_nee(med: Medium, E0: float, mfp: list[float], n_hist: int = 200000,
                  n_batch: int = 10, seed: int = 33, response: str = "air_kerma"):
    """Buildup factor of an isotropic point source in an infinite medium.

    B(mu r) = (collided + uncollided response) / (uncollided response) at the
    distances r = mfp/mu(E0).  Next-event estimator: every collision site
    sends an expected contribution to each detector on the z axis (Klein-
    Nishina probability toward the detector, attenuation to it).
    response: 'air_kerma' (exposure-type) or 'absorbed' (energy absorption in
    the medium itself; needs a NIST table, i.e. water/concrete/air).
    Returns dict(mfp, B, se) with batch standard errors.
    """
    rng = np.random.default_rng(seed)
    mu0 = float(med.mu(E0))
    d = np.array(mfp, dtype=float) / mu0
    if response == "air_kerma":
        resp = air_kerma_response
    else:
        key = med.name
        resp = lambda E: np.asarray(E) * mu_en_rho(key, E)   # noqa: E731
    r0 = float(resp(E0))
    unc = r0 * np.exp(-mu0 * d) / (4 * math.pi * d**2)
    r_kill = d.max() + 12.0 / mu0
    per = n_hist // n_batch
    sums = np.zeros((n_batch, d.size))
    for b in range(n_batch):
        pos = np.zeros((per, 3))
        dr = _iso(per, rng)
        E = np.full(per, E0)
        w = np.ones(per)
        while E.size:
            mut = med.mu(E)
            s = -np.log(rng.uniform(size=E.size)) / mut
            pos = pos + dr * s[:, None]
            alive = np.linalg.norm(pos, axis=1) < r_kill
            pos, dr, E, w, mut = pos[alive], dr[alive], E[alive], w[alive], mut[alive]
            if E.size == 0:
                break
            pc = med.mu(E, "incoh") / mut
            pp = med.mu(E, "pair") / mut
            # next-event contributions of this collision to every detector
            for j, dz in enumerate(d):
                v = np.array([0.0, 0.0, dz]) - pos
                ell = np.linalg.norm(v, axis=1)
                om = v / ell[:, None]
                ct = np.einsum("ij,ij->i", dr, om)
                a = E / ME_C2
                Ep = E / (1.0 + a * (1.0 - ct))
                c_c = w * pc * kn_pdf_solid_angle(E, ct) * np.exp(-med.mu(Ep) * ell) / ell**2 * resp(Ep)
                c_p = w * pp * 2.0 / (4 * math.pi) * np.exp(-float(med.mu(ME_C2)) * ell) / ell**2 * float(resp(ME_C2))
                sums[b, j] += float(np.sum(c_c + c_p))
            # analog continuation
            u = rng.uniform(size=E.size)
            comp = u < pc
            pair = (~comp) & (u < pc + pp)
            # Compton
            ic = np.where(comp)[0]
            ct = kn_sample_cos(E[ic], rng)
            a = E[ic] / ME_C2
            En = E[ic] / (1.0 + a * (1.0 - ct))
            dn = _rotate(dr[ic], ct, rng)
            # pair -> 0.511 MeV photon, weight 2, isotropic
            ip = np.where(pair)[0]
            posn = np.concatenate([pos[ic], pos[ip]])
            drn = np.concatenate([dn, _iso(ip.size, rng)])
            En = np.concatenate([En, np.full(ip.size, ME_C2)])
            wn = np.concatenate([w[ic], 2.0 * w[ip]])
            keep = En > max(med.e_cut, 0.021)
            pos, dr, E, w = posn[keep], drn[keep], En[keep], wn[keep]
    B_batch = 1.0 + sums / per / unc
    return {"mfp": np.array(mfp, dtype=float), "B": B_batch.mean(axis=0),
            "se": B_batch.std(axis=0, ddof=1) / math.sqrt(n_batch), "E0": E0,
            "medium": med.name, "response": response, "n_hist": n_hist}


def _inside_length(p0, d, s, R):
    """Length of the segment p0 + t d, 0<=t<=s inside the sphere |x|<R, for each R."""
    b = np.einsum("ij,ij->i", p0, d)
    c = np.einsum("ij,ij->i", p0, p0)
    disc = b[:, None] ** 2 - c[:, None] + R[None, :] ** 2
    sq = np.sqrt(np.maximum(disc, 0.0))
    t1 = -b[:, None] - sq
    t2 = -b[:, None] + sq
    lo = np.maximum(t1, 0.0)
    hi = np.minimum(t2, s[:, None])
    return np.where(disc > 0.0, np.maximum(hi - lo, 0.0), 0.0)


def point_buildup(med: Medium, E0: float, edges_mfp, n_hist: int = 2000000,
                  n_batch: int = 10, seed: int = 33, response: str = "air_kerma",
                  chunk: int = 100000, split_mfp: float | None = None,
                  split_factor: int = 6):
    """Buildup of an isotropic point source in an infinite medium by the
    TRACK-LENGTH estimator in concentric shells (analog tracking).

    edges_mfp: shell edges in mean free paths of the source energy.  For each
    shell k the response density is sum(w * resp(E) * track length) / (N V_k);
    the uncollided density averaged over the same shell is exact, so
        B_k = 1 + scattered response density / uncollided density  (shell averages;
        the uncollided term is exact, only the scattered part is tallied).
    The shell is labelled by the uncollided-weighted mean distance r_eff.
    split_mfp: if given, geometry splitting / Russian roulette with cells of
    this width (in mfp of the source energy) and `split_factor` copies per
    cell crossed outward (Chapter 33, lesson on variance reduction).
    Returns mfp_eff, B, se (standard error over batches), plus the run size.
    """
    rng = np.random.default_rng(seed)
    mu0 = float(med.mu(E0))
    edges = np.array(edges_mfp, dtype=float)
    R = edges / mu0
    if callable(response):
        resp = response
    elif response == "air_kerma":
        resp = air_kerma_response
    else:
        key = med.name
        resp = lambda E: np.asarray(E) * mu_en_rho(key, E)   # noqa: E731
    r0 = float(resp(E0))
    V = 4.0 * math.pi / 3.0 * (R[1:] ** 3 - R[:-1] ** 3)
    unc = r0 * (np.exp(-mu0 * R[:-1]) - np.exp(-mu0 * R[1:])) / mu0 / V      # exact shell mean
    r_kill = R[-1] + 8.0 / mu0
    per = n_hist // n_batch
    dens = np.zeros((n_batch, V.size))
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            pos = np.zeros((n, 3))
            dr = _iso(n, rng)
            E = np.full(n, E0)
            w = np.ones(n)
            cell = np.zeros(n, dtype=int)
            sc = np.zeros(n, dtype=float)       # 1 after the first collision
            while E.size:
                mut = med.mu(E)
                s = -np.log(rng.uniform(size=E.size)) / mut
                L = _inside_length(pos, dr, s, R)
                dl = L[:, 1:] - L[:, :-1]
                dens[b] += (w * sc * resp(E)) @ dl
                pos = pos + dr * s[:, None]
                rr = np.sqrt(np.einsum("ij,ij->i", pos, pos))
                alive = rr < r_kill
                pos, dr, E, w, mut = pos[alive], dr[alive], E[alive], w[alive], mut[alive]
                cell, rr, sc = cell[alive], rr[alive], sc[alive]
                if E.size == 0:
                    break
                if split_mfp is not None:
                    k1 = np.floor(rr * mu0 / split_mfp).astype(int)
                    dk = k1 - cell
                    reps = np.where(dk > 0, np.minimum(split_factor ** np.maximum(dk, 0), 400), 1)
                    p_surv = np.where(dk < 0, float(split_factor) ** dk, 1.0)   # dk<0: p = m^dk
                    surv = rng.uniform(size=E.size) < p_surv
                    w = np.where(dk < 0, w / p_surv, w / reps)
                    cell = k1
                    keep0 = np.where(surv)[0]
                    idx = np.repeat(keep0, reps[keep0])
                    pos, dr, E, w, mut, cell, sc = pos[idx], dr[idx], E[idx], w[idx], mut[idx], cell[idx], sc[idx]
                    if E.size == 0:
                        break
                pc = med.mu(E, "incoh") / mut
                pp = med.mu(E, "pair") / mut
                u = rng.uniform(size=E.size)
                comp = u < pc
                pair = (~comp) & (u < pc + pp)
                ic = np.where(comp)[0]
                ct = kn_sample_cos(E[ic], rng)
                a = E[ic] / ME_C2
                En = E[ic] / (1.0 + a * (1.0 - ct))
                dn = _rotate(dr[ic], ct, rng)
                ip = np.where(pair)[0]
                pos = np.concatenate([pos[ic], pos[ip]])
                dr = np.concatenate([dn, _iso(ip.size, rng)])
                En = np.concatenate([En, np.full(ip.size, ME_C2)])
                w = np.concatenate([w[ic], 2.0 * w[ip]])
                cell = np.concatenate([cell[ic], cell[ip]])
                sc = np.ones(cell.size)
                keep = En > max(med.e_cut, 0.021)
                pos, dr, E, w, cell, sc = pos[keep], dr[keep], En[keep], w[keep], cell[keep], sc[keep]
    B_batch = 1.0 + dens / per / V / unc          # 1 = uncollided term, exact
    # uncollided-weighted mean distance of each shell, in mfp
    a, bq = edges[:-1], edges[1:]
    num = (a + 1) * np.exp(-a) - (bq + 1) * np.exp(-bq)
    den = np.exp(-a) - np.exp(-bq)
    return {"mfp": num / den, "edges": edges, "B": B_batch.mean(axis=0),
            "se": B_batch.std(axis=0, ddof=1) / math.sqrt(n_batch), "E0": E0,
            "medium": med.name, "response": response, "n_hist": n_hist}


def interp_B(res: dict, x):
    """Log-linear interpolation of a shell-run result at distances x (mfp)."""
    return np.exp(np.interp(x, res["mfp"], np.log(res["B"])))


# ------------------------------------------------------- MC: broad beam, slab
def slab_buildup(med: Medium, E0: float, mfp: list[float], n_hist: int = 400000,
                 n_batch: int = 10, seed: int = 330, response: str = "air_kerma",
                 first_exit: bool = True):
    """Broad-beam (plane normal source) buildup behind a slab, no backscatter
    from behind.  One run serves every thickness: a photon is tallied at its
    first forward crossing of each plane (it has left that thinner slab then).
    Fluence weighting 1/|cos| for the exiting photons (planar flux estimator).

    first_exit=True (the default since 2026-12-23) marks every crossing.  The first
    version, first_exit=False, marked a plane only when the photon had already
    collided.  A photon that goes through a thin plane uncollided, is scattered back
    behind it and returns was then counted although it had left that slab: about
    +1 % (test_slab_counts_first_exit).  The thickest plane is the same in both.
    """
    rng = np.random.default_rng(seed)
    mu0 = float(med.mu(E0))
    zs = np.array(mfp, dtype=float) / mu0
    if response == "air_kerma":
        resp = air_kerma_response
    else:
        key = med.name
        resp = lambda E: np.asarray(E) * mu_en_rho(key, E)   # noqa: E731
    r0 = float(resp(E0))
    unc = r0 * np.exp(-np.array(mfp, dtype=float))
    per = n_hist // n_batch
    out = np.zeros((n_batch, zs.size))
    for b in range(n_batch):
        z = np.zeros(per)
        uz = np.ones(per)
        # direction cosine only is needed for the planar tally; keep a full
        # direction for scattering
        dr = np.zeros((per, 3))
        dr[:, 2] = 1.0
        E = np.full(per, E0)
        w = np.ones(per)
        crossed = np.zeros((per, zs.size), dtype=bool)
        # unscattered photons are handled analytically: the first flight to a
        # plane is part of the uncollided term, so tally everything that
        # exits after at least one collision, plus the uncollided term exactly.
        scattered = np.zeros(per, dtype=bool)
        idx = np.arange(per)
        while idx.size:
            mut = med.mu(E[idx])
            s = -np.log(rng.uniform(size=idx.size)) / mut
            znew = z[idx] + dr[idx, 2] * s
            # planes crossed forward during this flight
            for j, zp in enumerate(zs):
                hit = (z[idx] < zp) & (znew >= zp) & (~crossed[idx, j])
                if first_exit:
                    crossed[idx[hit], j] = True
                hit &= scattered[idx]
                if hit.any():
                    ii = idx[hit]
                    cosg = np.abs(dr[ii, 2])
                    out[b, j] += float(np.sum(w[ii] * resp(E[ii]) / np.maximum(cosg, 1e-6)))
                    crossed[ii, j] = True
            # photons that reached the thickest plane or left the front face die
            alive = (znew > 0.0) & (znew < zs.max())
            ii = idx[alive]
            z[ii] = znew[alive]
            idx = ii
            if idx.size == 0:
                break
            mut = med.mu(E[idx])
            pc = med.mu(E[idx], "incoh") / mut
            pp = med.mu(E[idx], "pair") / mut
            u = rng.uniform(size=idx.size)
            comp = u < pc
            pair = (~comp) & (u < pc + pp)
            keep = np.zeros(per, dtype=bool)
            ic = idx[comp]
            ct = kn_sample_cos(E[ic], rng)
            a = E[ic] / ME_C2
            E[ic] = E[ic] / (1.0 + a * (1.0 - ct))
            dr[ic] = _rotate(dr[ic], ct, rng)
            ip = idx[pair]
            E[ip] = ME_C2
            w[ip] = 2.0 * w[ip]
            dr[ip] = _iso(ip.size, rng)
            scat = comp | pair
            scattered[idx[scat]] = True
            living = scat & (E[idx] > max(med.e_cut, 0.021))
            idx = idx[living]
    B_batch = 1.0 + out / per / unc
    return {"mfp": np.array(mfp, dtype=float), "B": B_batch.mean(axis=0),
            "se": B_batch.std(axis=0, ddof=1) / math.sqrt(n_batch), "E0": E0,
            "medium": med.name, "response": response, "n_hist": n_hist}


# ---------------------------------------------------------- published forms
def berger(mur, C, D):
    """Berger form B = 1 + C mu r exp(D mu r) (Chilton 1967; ORNL-RSIC-26 Table A-6)."""
    mur = np.asarray(mur, dtype=float)
    return 1.0 + C * mur * np.exp(D * mur)


#: Table A-6 of ORNL-RSIC-26 (Schmidt 1970), ordinary concrete, point isotropic
#: source, TISSUE-KERMA columns (C, D, maximum fitting error).  Read from the page
#: image on 2026-12-03 (the text layer of the scan is unreliable).  Energies in MeV.
BERGER_CONCRETE_KERMA = {
    0.5: (1.3110, 0.08073, 0.12), 1.0: (1.0221, 0.05160, 0.09),
    2.0: (0.7744, 0.02456, 0.05), 3.0: (0.6525, 0.01258, 0.03),
    4.0: (0.5672, 0.00753, 0.02), 6.0: (0.4718, 0.00198, 0.01),
    8.0: (0.4203, 0.00096, 0.01), 10.0: (0.3716, 0.00127, 0.01)}


def gp_k(X, c, a, Xk, d):
    """K(E, X) of the geometric-progression form (Harima et al. 1986, Eq. 2)."""
    X = np.asarray(X, dtype=float)
    t = np.tanh(X / Xk - 2.0)
    return c * X**a + d * (t - np.tanh(-2.0)) / (1.0 - np.tanh(-2.0))


def gp_buildup(X, b, c, a, Xk, d):
    """Geometric-progression buildup, Harima et al. (1986) Eq. 1.

    B = 1 + (b - 1)(K^X - 1)/(K - 1) for K != 1, and 1 + (b - 1) X for K = 1.
    X is the distance in mean free paths of the source energy.
    """
    X = np.asarray(X, dtype=float)
    K = gp_k(X, c, a, Xk, d)
    lin = 1.0 + (b - 1.0) * X
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        gp = 1.0 + (b - 1.0) * (K**X - 1.0) / (K - 1.0)
    return np.where(np.abs(K - 1.0) < 1e-9, lin, gp)


def gp_fit(X, B, Xk0=14.0):
    """Least-squares fit of ln B by the G-P form; returns (b, c, a, Xk, d)."""
    from scipy.optimize import least_squares
    X, B = np.asarray(X, dtype=float), np.asarray(B, dtype=float)
    b0 = float(np.interp(1.0, X, B))

    def res(p):
        return np.log(gp_buildup(X, p[0], p[1], p[2], p[3], p[4])) - np.log(B)

    best = None
    for c0, a0, d0 in [(1.0, 0.0, 0.0), (1.0, 0.0, 0.1), (0.9, 0.02, -0.1), (1.1, -0.02, 0.1)]:
        r = least_squares(res, [b0, c0, a0, Xk0, d0],
                          bounds=([1.0, 0.0, -0.5, 1.0, -2.0], [20.0, 3.0, 0.5, 60.0, 2.0]))
        if best is None or r.cost < best.cost:
            best = r
    return tuple(best.x), float(np.max(np.abs(np.exp(best.fun) - 1.0)))


# --------------------------------------------------------------- point kernels
def e1(x):
    from scipy.special import exp1
    return exp1(x)


def sievert_line(a, L1, L2, mu_t_shield, mu_air=0.0):
    """Unscattered flux per unit line-source strength (1/cm of source length)
    at perpendicular distance a from the line, ends at signed distances L1<L2
    along the line (foot of the perpendicular at 0), shield of thickness t
    perpendicular (mu_t_shield = mu*t) between source and detector:
        phi = (S_l / (4 pi a)) [F(th2, b) - F(th1, b)],
        F(th, b) = integral_0^th exp(-b / cos(phi)) dphi,  b = mu t.
    """
    from scipy.integrate import quad

    def F(th):
        return quad(lambda p: math.exp(-mu_t_shield / math.cos(p)), 0.0, abs(th))[0] * (1 if th >= 0 else -1)

    th1, th2 = math.atan2(L1, a), math.atan2(L2, a)
    return (F(th2) - F(th1)) / (4 * math.pi * a)


def disk_on_axis(h, R, mu_t_shield):
    """Unscattered flux on the axis at distance h from a uniform disk source of
    radius R (strength 1 per cm^2), shield of perpendicular thickness t
    adjacent to the detector (b = mu t):  phi = (1/2) [E1(b) - E1(b sec th_R)];
    the b -> 0 limit is (1/4) ln(1 + R^2/h^2)."""
    th = math.atan2(R, h)
    b = mu_t_shield
    if b == 0.0:
        return 0.25 * math.log(1.0 + (R / h) ** 2)
    return 0.5 * (e1(b) - e1(b / math.cos(th)))


def sphere_volume_source(d, R, mu, n=4000):
    """Unscattered (self-attenuated) flux outside a uniform spherical volume
    source of radius R at distance d>R from the centre, source strength 1 per
    cm^3, attenuation mu inside the source only:
        phi = (1 / (4 pi mu)) * integral over solid angle of [1 - exp(-mu c)],
    c = chord length along the line of sight.  (Lines of sight, no 1/r^2.)"""
    th_max = math.asin(R / d)
    th = (np.arange(n) + 0.5) * th_max / n
    c = 2.0 * np.sqrt(np.maximum(R**2 - (d * np.sin(th)) ** 2, 0.0))
    # exact chord of the line of sight that hits the sphere
    integrand = (1.0 - np.exp(-mu * c)) * 2 * math.pi * np.sin(th)
    return float(np.sum(integrand) * th_max / n / (4 * math.pi * mu))


def sphere_far_fraction(y):
    """Share of the photons, flying towards a FAR detector, that leave a uniform
    sphere uncollided; y = mu R.  Parallel strings of length c each give
    (1 - exp(-mu c)) / mu instead of c; summed over the sphere:
        f = 3/(8 y^3) [2 y^2 - 1 + (1 + 2 y) exp(-2 y)]."""
    return 3.0 / (8.0 * y ** 3) * (2.0 * y * y - 1.0 + (1.0 + 2.0 * y) * math.exp(-2.0 * y))


def point_flux_uncollided(S, mu, r):
    return S * math.exp(-mu * r) / (4 * math.pi * r**2)


# --------------------------------------------------------------------- neutrons
#: Fast-neutron removal cross sections per unit mass (cm^2/g), calculated column
#: of Table A-1 of ORNL-RSIC-26 (Schmidt 1970), taken there from L. K. Zoller,
#: Nucleonics 22(8) 128 (1964).  Read from the page image on 2026-12-03.
#: Hydrogen is NOT in that table; see removal_hydrogen().
SIGMA_R_RHO = {"B": 0.0575, "C": 0.0502, "N": 0.0448, "O": 0.0405, "Na": 0.0322,
               "Mg": 0.0307, "Al": 0.0293, "Si": 0.0281, "P": 0.0271, "S": 0.0261,
               "K": 0.0237, "Ca": 0.0230, "Fe": 0.0198, "Pb": 0.0104}


def removal_hydrogen(sigma_r_water: float = 0.1030) -> float:
    """Hydrogen (Sigma_R/rho) in cm^2/g, inferred from water: the table above has
    no hydrogen row, so H is solved from a published water value (default
    0.1030 /cm at 1.000 g/cm^3, Lamarsh and Baratta 2001, Table 10.4, tag b).
    Measured value for hydrogen, AECD-3978 (Chapman and Storrs 1955), Table 2:
    0.598 +- 0.03 cm^2/g.  Compared in l_neutron.py with the ANL-6000 values of
    Chapter 24 (tag b): hydrogen -0.3 %, water -3.0 %."""
    wH, wO = 0.111898, 0.888102
    return (sigma_r_water - wO * SIGMA_R_RHO["O"]) / wH


def sigma_removal(mass_fractions: dict[str, float], rho: float, h_value: float | None = None) -> float:
    """Macroscopic removal cross section of a mixture, 1/cm:  sum_j rho w_j (Sigma_R/rho)_j."""
    hv = removal_hydrogen() if h_value is None else h_value
    tot = 0.0
    for sym, w in mass_fractions.items():
        k = hv if sym == "H" else SIGMA_R_RHO[sym]
        tot += rho * w * k
    return tot


def removal_diffusion_plane(x, sig_r, D2, sig_a2, phi0=1.0):
    """Two-group removal-diffusion for a normal broad beam on a slab:
    fast flux phi1 = phi0 exp(-Sigma_R x); slow flux from
        D phi2'' - Sigma_a2 phi2 = -Sigma_R phi1
    with a vanishing slow flux at the front face (a teaching simplification).
    Closed form: phi2 = C [exp(-Sigma_R x) - exp(-kappa x)],
        C = Sigma_R phi0 / (D (kappa^2 - Sigma_R^2)),  kappa = sqrt(Sigma_a2/D)."""
    kap = math.sqrt(sig_a2 / D2)
    C = sig_r * phi0 / (D2 * (kap**2 - sig_r**2))
    x = np.asarray(x, dtype=float)
    return phi0 * np.exp(-sig_r * x), C * (np.exp(-sig_r * x) - np.exp(-kap * x))
