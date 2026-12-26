"""Chapter 11 model: forward and adjoint multigroup diffusion, perturbation
theory and reactivity worth. Pure functions; programs read the inputs from
the register (common.py) and print.

Discretisation: cell-centred finite volumes on a tensor mesh (1D slab = one
row of cells with reflective y faces). Every equation is integrated over its
cell, so the loss matrix A and the production matrix F of

    A phi = (1/k) F phi                         (eq-ch11-eigen)

are such that the discrete adjoint problem is the TRANSPOSE problem
A^T phi+ = (1/k) F^T phi+ with the plain dot product (eq-ch11-discrete-adj).
Unknown ordering: index = g * ncell + cell, cell = j * nx + i.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ------------------------------------------------------------------ materials

@dataclass(frozen=True)
class Mat:
    """Homogenised group constants (cm, 1/cm). Group 1 is the fastest.

    D, sa, nsf, sf: per group; chi: fission spectrum; s: downscatter matrix
    s[g][h] = Sigma_s(g -> h) for h != g (removal out of g into h)."""
    name: str
    D: tuple
    sa: tuple
    nsf: tuple
    s: tuple
    chi: tuple = (1.0, 0.0)
    sf: tuple = (0.0, 0.0)

    @property
    def G(self) -> int:
        return len(self.D)

    def removal(self, g: int) -> float:
        return sum(self.s[g][h] for h in range(self.G) if h != g)


def two_group(name, D1, D2, sa1, sa2, sr, nsf1=0.0, nsf2=0.0, sf1=0.0, sf2=0.0):
    """Two-group material with removal Sigma_r = Sigma_s(1 -> 2), chi = (1, 0)."""
    return Mat(name, (D1, D2), (sa1, sa2), (nsf1, nsf2),
               ((0.0, sr), (0.0, 0.0)), (1.0, 0.0), (sf1, sf2))


def one_group(name, D, sa, nsf=0.0, sf=0.0):
    return Mat(name, (D,), (sa,), (nsf,), ((0.0,),), (1.0,), (sf,))


def kinf_two_group(m: Mat) -> float:
    """k_inf = (nsf1 + nsf2 Sr/sa2) / (sa1 + Sr)   (eq-ch11-kinf2)."""
    sr = m.s[0][1]
    return (m.nsf[0] + m.nsf[1] * sr / m.sa[1]) / (m.sa[0] + sr)


def migration_area(m: Mat) -> float:
    """M^2 = tau + L^2 = D1/(sa1 + Sr) + D2/sa2 (two-group)."""
    sr = m.s[0][1]
    return m.D[0] / (m.sa[0] + sr) + m.D[1] / m.sa[1]


def collapse_one_group(m: Mat) -> Mat:
    """Modified one-group constants that keep k_inf and M^2 of a two-group
    material: infinite-medium spectrum phi1/phi2 = sa2/Sr; Sigma_a is the
    spectrum-weighted absorption; D = M^2 Sigma_a; nsf = k_inf Sigma_a."""
    sr = m.s[0][1]
    w1, w2 = m.sa[1], sr                     # phi1 : phi2 = sa2 : Sr
    sa = (m.sa[0] * w1 + m.sa[1] * w2) / (w1 + w2)
    nsf = kinf_two_group(m) * sa if (m.nsf[0] or m.nsf[1]) else 0.0
    sf = (m.sf[0] * w1 + m.sf[1] * w2) / (w1 + w2)
    return one_group(m.name + "-1g", migration_area(m) * sa, sa, nsf, sf)


def add_absorption(m: Mat, dsa: tuple, name: str | None = None) -> Mat:
    return replace(m, name=name or m.name,
                   sa=tuple(a + d for a, d in zip(m.sa, dsa)))


def blend(name: str, parts: list[tuple[Mat, float]]) -> Mat:
    """Volume-weighted mixture of materials (fractions sum to 1). D is
    blended through the transport cross section 1/(3D) (Sigma_tr weighting)."""
    G = parts[0][0].G
    tot = sum(f for _, f in parts)
    fr = [(m, f / tot) for m, f in parts]
    D = tuple(1.0 / sum(f / m.D[g] for m, f in fr) for g in range(G))
    sa = tuple(sum(f * m.sa[g] for m, f in fr) for g in range(G))
    nsf = tuple(sum(f * m.nsf[g] for m, f in fr) for g in range(G))
    sf = tuple(sum(f * m.sf[g] for m, f in fr) for g in range(G))
    s = tuple(tuple(sum(f * m.s[g][h] for m, f in fr) for h in range(G))
              for g in range(G))
    return Mat(name, D, sa, nsf, s, parts[0][0].chi, sf)


# ------------------------------------------------------------------ mesh

@dataclass
class Mesh:
    """Tensor mesh: dx (nx,), dy (ny,), material index per cell (ny, nx),
    a list of materials and the boundary conditions (x-, x+, y-, y+) chosen
    from 'zero' (phi = 0 on the face), 'marshak' (J = phi/2) or 'reflect'."""
    dx: np.ndarray
    dy: np.ndarray
    imat: np.ndarray
    mats: list
    bc: tuple = ("zero", "zero", "reflect", "reflect")
    bz2: float = 0.0                  # axial buckling (1/cm^2), 2D models only
    x0: float = 0.0
    y0: float = 0.0
    tags: dict = field(default_factory=dict)

    @property
    def nx(self) -> int:
        return len(self.dx)

    @property
    def ny(self) -> int:
        return len(self.dy)

    @property
    def n(self) -> int:
        return self.nx * self.ny

    @property
    def G(self) -> int:
        return self.mats[0].G

    def xc(self) -> np.ndarray:
        return self.x0 + np.cumsum(self.dx) - self.dx / 2

    def yc(self) -> np.ndarray:
        return self.y0 + np.cumsum(self.dy) - self.dy / 2

    def volumes(self) -> np.ndarray:
        return np.outer(self.dy, self.dx).ravel()

    def cell(self, x: float, y: float = 0.0) -> int:
        """Index of the cell that contains (x, y)."""
        ex = self.x0 + np.concatenate([[0.0], np.cumsum(self.dx)])
        ey = self.y0 + np.concatenate([[0.0], np.cumsum(self.dy)])
        i = int(np.clip(np.searchsorted(ex, x, side="right") - 1, 0, self.nx - 1))
        j = int(np.clip(np.searchsorted(ey, y, side="right") - 1, 0, self.ny - 1))
        return j * self.nx + i

    def with_mats(self, imat=None, mats=None) -> "Mesh":
        return replace(self, imat=self.imat if imat is None else imat,
                       mats=self.mats if mats is None else mats)


def layer_cells(mesh: "Mesh", x0: float, width: float) -> np.ndarray:
    """Cells of a 1D mesh whose centres lie in [x0 - w/2, x0 + w/2)."""
    x = mesh.xc()
    return (x >= x0 - width / 2 - 1e-9) & (x < x0 + width / 2 - 1e-9)


def slab_mesh(regions: list[tuple[float, int, Mat]], bc=("zero", "zero")) -> Mesh:
    """1D slab from [(thickness cm, cells, material), ...] left to right."""
    mats, dx, im = [], [], []
    for width, cells, m in regions:
        if m not in mats:
            mats.append(m)
        dx += [width / cells] * cells
        im += [mats.index(m)] * cells
    return Mesh(np.array(dx), np.array([1.0]), np.array([im]), mats,
                (bc[0], bc[1], "reflect", "reflect"))


def _face_cond(D_a, h_a, D_b, h_b):
    return 1.0 / (h_a / (2 * D_a) + h_b / (2 * D_b))


def _bc_cond(kind, D, h):
    if kind == "zero":
        return 2 * D / h
    if kind == "marshak":
        return 1.0 / (h / (2 * D) + 2.0)
    return 0.0


def operators(mesh: Mesh):
    """Volume-integrated loss matrix A and production matrix F (CSR)."""
    nx, ny, n, G = mesh.nx, mesh.ny, mesh.n, mesh.G
    V = mesh.volumes()
    im = mesh.imat
    mats = mesh.mats
    idx = np.arange(n).reshape(ny, nx)
    dxm = np.broadcast_to(mesh.dx[None, :], (ny, nx))
    dym = np.broadcast_to(mesh.dy[:, None], (ny, nx))
    rows, cols, vals = [], [], []
    frows, fcols, fvals = [], [], []

    def table(f):
        return np.array([f(m) for m in mats])[im]

    for g in range(G):
        Dg = table(lambda m: m.D[g])
        diag = np.zeros((ny, nx))
        # x faces
        cx = 1.0 / (dxm[:, :-1] / (2 * Dg[:, :-1]) + dxm[:, 1:] / (2 * Dg[:, 1:])) * dym[:, :-1]
        diag[:, :-1] += cx
        diag[:, 1:] += cx
        a, b = idx[:, :-1].ravel() + g * n, idx[:, 1:].ravel() + g * n
        rows += [a, b]; cols += [b, a]; vals += [-cx.ravel(), -cx.ravel()]
        # y faces
        cy = 1.0 / (dym[:-1, :] / (2 * Dg[:-1, :]) + dym[1:, :] / (2 * Dg[1:, :])) * dxm[:-1, :]
        diag[:-1, :] += cy
        diag[1:, :] += cy
        a, b = idx[:-1, :].ravel() + g * n, idx[1:, :].ravel() + g * n
        rows += [a, b]; cols += [b, a]; vals += [-cy.ravel(), -cy.ravel()]
        for j in range(ny):
            diag[j, 0] += _bc_cond(mesh.bc[0], Dg[j, 0], mesh.dx[0]) * mesh.dy[j]
            diag[j, -1] += _bc_cond(mesh.bc[1], Dg[j, -1], mesh.dx[-1]) * mesh.dy[j]
        for i in range(nx):
            diag[0, i] += _bc_cond(mesh.bc[2], Dg[0, i], mesh.dy[0]) * mesh.dx[i]
            diag[-1, i] += _bc_cond(mesh.bc[3], Dg[-1, i], mesh.dy[-1]) * mesh.dx[i]
        rem = table(lambda m: m.sa[g] + m.removal(g) + m.D[g] * mesh.bz2).ravel()
        d = diag.ravel() + rem * V
        ii = np.arange(n)
        rows.append(ii + g * n); cols.append(ii + g * n); vals.append(d)
        for h in range(G):
            if h != g:
                sgh = table(lambda m: m.s[g][h]).ravel() * V
                nz = np.nonzero(sgh)[0]
                rows.append(nz + h * n); cols.append(nz + g * n); vals.append(-sgh[nz])
            prod = table(lambda m: m.chi[h] * m.nsf[g]).ravel() * V
            nz = np.nonzero(prod)[0]
            frows.append(nz + h * n); fcols.append(nz + g * n); fvals.append(prod[nz])
    cat = np.concatenate
    A = sp.csr_matrix((cat(vals), (cat(rows), cat(cols))), shape=(G * n, G * n))
    F = sp.csr_matrix((cat(fvals), (cat(frows), cat(fcols))), shape=(G * n, G * n))
    return A, F


def power_iteration(A, F, adjoint=False, tol=1e-11, maxit=20000, guess=None):
    """Fundamental mode of A phi = (1/k) F phi (or of the transposed problem).
    Returns (k, phi, iterations); phi normalised to max 1 (non-negative)."""
    if adjoint:
        A, F = A.T.tocsc(), F.T.tocsr()
    lu = spla.splu(sp.csc_matrix(A))
    phi = np.ones(A.shape[0]) if guess is None else guess.copy()
    k = 1.0
    src = F @ phi
    for it in range(1, maxit + 1):
        new = lu.solve(src / k)
        src_new = F @ new
        k_new = k * src_new.sum() / src.sum() if src.sum() != 0 else k
        if adjoint and src.sum() == 0:
            raise ValueError("no production")
        scale_new, scale_old = np.max(np.abs(new)), np.max(np.abs(phi))
        dphi = np.max(np.abs(new / scale_new - phi / scale_old))
        phi, src = new, src_new
        if abs(k_new - k) < tol and dphi < 1e-9:
            k = k_new
            break
        k = k_new
    phi = phi / phi[np.argmax(np.abs(phi))]
    return k, phi, it


def solve(mesh: Mesh, adjoint_too=True):
    """Forward (and adjoint) fundamental mode. Returns a dict with A, F, k,
    phi, phia (adjoint, or None)."""
    A, F = operators(mesh)
    k, phi, it = power_iteration(A, F)
    out = {"A": A, "F": F, "k": k, "phi": phi, "it": it, "mesh": mesh, "phia": None}
    if adjoint_too:
        ka, phia, ita = power_iteration(A, F, adjoint=True)
        out.update(ka=ka, phia=phia, ita=ita)
    return out


def group(vec: np.ndarray, mesh: Mesh, g: int) -> np.ndarray:
    """Group g of a flattened flux vector, shaped (ny, nx)."""
    n = mesh.n
    return vec[g * n:(g + 1) * n].reshape(mesh.ny, mesh.nx)


def rho(k: float) -> float:
    """Reactivity rho = (k - 1)/k = 1 - 1/k."""
    return 1.0 - 1.0 / k


# ------------------------------------------------------------------ perturbation

def first_order_drho(sol, A2, F2) -> float:
    """First-order perturbation (eq-ch11-first-order), discrete form:
    drho = -<phi+, (dA - lambda dF) phi> / <phi+, F phi>, lambda = 1/k."""
    lam = 1.0 / sol["k"]
    dA, dF = A2 - sol["A"], F2 - sol["F"]
    num = sol["phia"] @ ((dA - lam * dF) @ sol["phi"])
    return -num / (sol["phia"] @ (sol["F"] @ sol["phi"]))


def exact_drho_formula(sol, A2, F2, k2, phi2) -> float:
    """Exact perturbation formula (eq-ch11-exact): perturbed flux, unperturbed
    adjoint, perturbed eigenvalue: drho = -<phi+, (dA - lambda' dF) phi'> /
    <phi+, F phi'>. Equals rho(k2) - rho(k) to round-off."""
    lam2 = 1.0 / k2
    dA, dF = A2 - sol["A"], F2 - sol["F"]
    num = sol["phia"] @ ((dA - lam2 * dF) @ phi2)
    return -num / (sol["phia"] @ (sol["F"] @ phi2))


def perturb(sol, mesh2: Mesh):
    """Exact (re-solved) and first-order reactivity change for a new mesh
    (same geometry, changed materials). Returns dict."""
    A2, F2 = operators(mesh2)
    k2, phi2, _ = power_iteration(A2, F2, guess=sol["phi"])
    return {"k2": k2, "exact": rho(k2) - rho(sol["k"]),
            "first": first_order_drho(sol, A2, F2),
            "formula": exact_drho_formula(sol, A2, F2, k2, phi2),
            "phi2": phi2, "A2": A2, "F2": F2}


def drho_terms(sol, mesh2: Mesh) -> dict:
    """First-order reactivity split into leakage (D), absorption, removal
    (downscatter) and fission terms, by changing one constant at a time."""
    base = sol["mesh"]
    if len(base.mats) != len(mesh2.mats) or not np.array_equal(base.imat, mesh2.imat):
        raise ValueError("drho_terms needs the same material map (changed materials only)")
    out = {}
    fields = {"leakage": "D", "absorption": "sa", "removal": "s", "fission": "nsf"}
    for key, attr in fields.items():
        mats = [replace(m0, **{attr: getattr(m1, attr)})
                for m0, m1 in zip(base.mats, mesh2.mats)]
        A2, F2 = operators(base.with_mats(mats=mats))
        out[key] = first_order_drho(sol, A2, F2)
    return out


def scale_density(m: Mat, f: float, name: str | None = None) -> Mat:
    """Material at f times its density: every Sigma x f, D / f."""
    G = m.G
    return Mat(name or f"{m.name}x{f:g}", tuple(d / f for d in m.D),
               tuple(a * f for a in m.sa), tuple(v * f for v in m.nsf),
               tuple(tuple(m.s[g][h] * f for h in range(G)) for g in range(G)),
               m.chi, tuple(v * f for v in m.sf))


def interp(field2d: np.ndarray, mesh: Mesh, x: float, y: float = None) -> float:
    """Bilinear interpolation of a cell-centred field (ny, nx) at (x, y)."""
    xc = mesh.xc()
    if mesh.ny == 1:
        return float(np.interp(x, xc, field2d[0]))
    yc = mesh.yc()
    i = int(np.clip(np.searchsorted(xc, x) - 1, 0, mesh.nx - 2))
    j = int(np.clip(np.searchsorted(yc, y) - 1, 0, mesh.ny - 2))
    tx = (x - xc[i]) / (xc[i + 1] - xc[i])
    ty = (y - yc[j]) / (yc[j + 1] - yc[j])
    f = field2d
    return float((1 - tx) * (1 - ty) * f[j, i] + tx * (1 - ty) * f[j, i + 1]
                 + (1 - tx) * ty * f[j + 1, i] + tx * ty * f[j + 1, i + 1])


def values_at(sol, x: float, y: float = 0.0) -> tuple:
    """([phi_g], [phi+_g]) at a point, per group (bilinear)."""
    mesh = sol["mesh"]
    ph = [interp(group(sol["phi"], mesh, g), mesh, x, y) for g in range(mesh.G)]
    pa = [interp(group(sol["phia"], mesh, g), mesh, x, y) for g in range(mesh.G)]
    return ph, pa


def importance_weight(sol, cell) -> tuple:
    """(phi_g, phi+_g) per group at a cell index, or at a point (x, y)."""
    if isinstance(cell, tuple):
        return values_at(sol, *cell)
    mesh = sol["mesh"]
    n = mesh.n
    return ([sol["phi"][g * n + cell] for g in range(mesh.G)],
            [sol["phia"][g * n + cell] for g in range(mesh.G)])


def norm_production(sol) -> float:
    """<phi+, F phi> (volume-integrated; per cm of height in 2D)."""
    return float(sol["phia"] @ (sol["F"] @ sol["phi"]))


def point_worth(sol, cell: int, strength: tuple, axial: float = 1.0) -> float:
    """Reactivity of a small absorber (no self-shielding) at a cell, first
    order (eq-ch11-sample): drho = -sum_g s_g phi_g phi+_g / <phi+, F phi>,
    s_g = N sigma_g (cm^2, atoms x cross section). In a 2D model the result
    is per cm of core height; `axial` converts it to a 3D sample
    (eq-ch11-axial: c(z0)^2 / int c^2 dz, 1/cm)."""
    ph, pa = importance_weight(sol, cell)
    num = sum(s * f * a for s, f, a in zip(strength, ph, pa))
    return -num / norm_production(sol) * axial


def danger(sol, cell: int, g: int, axial: float = 1.0) -> float:
    """Danger coefficient: -drho per unit absorption strength N sigma in
    group g (1/cm^2): phi_g phi+_g / <phi+, F phi> (times the axial factor)."""
    ph, pa = importance_weight(sol, cell)
    return ph[g] * pa[g] / norm_production(sol) * axial


# ------------------------------------------------------------------ axial and units

def axial_factor(H: float, delta: float, z0: float = 0.0) -> float:
    """c(z0)^2 / int_{-H/2}^{H/2} c(z)^2 dz with c = cos(pi z / Ht),
    Ht = H + 2 delta (chopped cosine; eq-ch11-axial). Unit 1/cm."""
    Ht = H + 2 * delta
    integral = H / 2 + Ht / (2 * math.pi) * math.sin(math.pi * H / Ht)
    return math.cos(math.pi * z0 / Ht) ** 2 / integral


def axial_mean(H: float, delta: float) -> float:
    """Mean of c(z) over the active height: (2 Ht / (pi H)) sin(pi H / 2Ht)."""
    Ht = H + 2 * delta
    return 2 * Ht / (math.pi * H) * math.sin(math.pi * H / (2 * Ht))


def axial_bz2(H: float, delta: float) -> float:
    return (math.pi / (H + 2 * delta)) ** 2


def dollars(drho: float, beta_eff: float) -> float:
    return drho / beta_eff


def pcm(drho: float) -> float:
    return drho * 1e5


# ------------------------------------------------------------------ analytic checks

def bare_slab_k(m: Mat, a: float) -> float:
    """One-group bare slab of thickness a, phi = 0 on the faces:
    k = nsf / (sa + D B^2), B = pi/a."""
    B2 = (math.pi / a) ** 2
    return m.nsf[0] / (m.sa[0] + m.D[0] * B2)


def bare_slab_k2(m: Mat, a: float) -> float:
    """Two-group bare slab: k = [nsf1 + nsf2 Sr/(sa2 + D2 B^2)]/(sa1 + Sr + D1 B^2)."""
    B2 = (math.pi / a) ** 2
    sr = m.s[0][1]
    return (m.nsf[0] + m.nsf[1] * sr / (m.sa[1] + m.D[1] * B2)) / (m.sa[0] + sr + m.D[0] * B2)


def bare_slab_point_worth(m: Mat, a: float, x0: float, dsa_delta: float) -> float:
    """First-order worth of a thin absorber (Sigma_a x thickness = dsa_delta,
    cm^0) at x0 from the centre of a one-group bare slab:
    drho = -dsa_delta cos^2(pi x0/a) / (nsf a/2)   (eq-ch11-slab-worth)."""
    return -dsa_delta * math.cos(math.pi * x0 / a) ** 2 / (m.nsf[0] * a / 2)


def rod_integral_fraction(z: float, H: float) -> float:
    """Fraction of the total worth of a rod inserted to depth z in a bare
    core of height H (first order, sin^2 weighting):
    z/H - sin(2 pi z/H)/(2 pi)   (eq-ch11-scurve)."""
    return z / H - math.sin(2 * math.pi * z / H) / (2 * math.pi)


def rod_differential_fraction(z: float, H: float) -> float:
    """d(fraction)/dz = (2/H) sin^2(pi z / H)  (1/cm)."""
    return 2.0 / H * math.sin(math.pi * z / H) ** 2


# ------------------------------------------------------------------ Monte Carlo

@dataclass(frozen=True)
class MCSlab:
    """One-speed slab for the toy Monte Carlo: isotropic scattering, vacuum
    faces at 0 and a; an absorber layer [x1, x2] with extra Sigma_a."""
    a: float
    st: float
    ss: float
    nsf: float
    x1: float = 0.0
    x2: float = 0.0
    dsa: float = 0.0

    def sigt(self, x):
        return self.st + np.where((x >= self.x1) & (x < self.x2), self.dsa, 0.0)


def mc_keff(slab: MCSlab, n: int, inactive: int, active: int, seed: int,
            bank0=None):
    """Analog k-eigenvalue Monte Carlo, one speed (delta tracking with the
    majorant st + dsa). Each fission produces nsf/sa_f ... analog: at a
    collision in fuel, scatter with p = ss/sigt(x), else absorb; an absorption
    in fuel (outside the absorber layer's extra part) yields nu = nsf/(st-ss)
    neutrons on average (integer sampling). Returns (k per active generation,
    final bank). Generation estimator k_n = (sites produced)/n."""
    rng = np.random.default_rng(seed)
    smaj = slab.st + slab.dsa
    sa_f = slab.st - slab.ss
    nu = slab.nsf / sa_f
    bank = rng.uniform(0, slab.a, n) if bank0 is None else bank0
    ks = []
    for gen in range(inactive + active):
        # resample the bank to n starting sites
        x = rng.choice(bank, n, replace=True) if len(bank) else rng.uniform(0, slab.a, n)
        mu = rng.uniform(-1, 1, n)
        alive = np.ones(n, bool)
        sites = []
        while alive.any():
            idx = np.nonzero(alive)[0]
            d = -np.log(rng.random(idx.size)) / smaj
            xn = x[idx] + mu[idx] * d
            out = (xn < 0) | (xn > slab.a)
            alive[idx[out]] = False
            idx, xn = idx[~out], xn[~out]
            x[idx] = xn
            st_loc = slab.sigt(xn)
            real = rng.random(idx.size) < st_loc / smaj
            idx, xn, st_loc = idx[real], xn[real], st_loc[real]
            r = rng.random(idx.size) * st_loc
            scat = r < slab.ss
            mu[idx[scat]] = rng.uniform(-1, 1, scat.sum())
            ab = ~scat
            fis = ab & (r < slab.st)          # absorption in the fuel part
            nf = np.floor(nu + rng.random(fis.sum())).astype(int)
            sites.append(np.repeat(xn[fis], nf))
            alive[idx[ab]] = False
        bank = np.concatenate(sites) if sites else np.array([])
        if gen >= inactive:
            ks.append(len(bank) / n)
    return np.array(ks), bank


def batch_stats(ks: np.ndarray) -> tuple[float, float]:
    """Mean and standard deviation of the mean (generations treated as
    independent: an underestimate when they are correlated)."""
    return float(ks.mean()), float(ks.std(ddof=1) / math.sqrt(len(ks)))


def drho_from_k(k1, s1, k2, s2, rho_cov: float = 0.0) -> tuple[float, float]:
    """drho = 1/k1 - 1/k2 and its standard deviation from independent (or
    correlated, covariance of 1/k given) estimates."""
    d = 1.0 / k1 - 1.0 / k2
    var = (s1 / k1 ** 2) ** 2 + (s2 / k2 ** 2) ** 2 - 2 * rho_cov
    return d, math.sqrt(max(var, 0.0))


def histories_needed(sigma_k_ref: float, n_ref: float, worth: float, z: float = 3.0) -> float:
    """Histories per run so that |worth| = z * sigma(drho) with two
    independent runs of equal sigma (sigma ~ 1/sqrt(N); k ~ 1)."""
    sig_needed = abs(worth) / (z * math.sqrt(2.0))
    return n_ref * (sigma_k_ref / sig_needed) ** 2
