"""Chapter 17 shared inputs: register keys in one place, the one-dimensional
Homayoun teaching slab with a central water trap (A-320), its twelve
two-group parameters, the component covariance of those parameters
(A-321, built from Appendix C uncertainties where they exist), and the
responses k, trap flux per fission and the worth of a trap target.

Group constants are Chapter 10's EIR two-group rows (TECDOC-233 App. F-3;
register group hrr_xs2g); the finite-volume operators and the power
iteration are Chapter 11's (companion/ch11/model.py), loaded with
homayoun.chapters.load so that no plain 'model' import collides."""
from __future__ import annotations

import functools
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch17/model.py)

R = data.reg
m11 = load(11, "model")

# the twelve parameters: (label, material, field, group index)
PARAMS = [
    ("fuel D1", "fuel", "D", 0), ("fuel D2", "fuel", "D", 1),
    ("fuel Sa1", "fuel", "sa", 0), ("fuel Sa2", "fuel", "sa", 1),
    ("fuel nSf1", "fuel", "nsf", 0), ("fuel nSf2", "fuel", "nsf", 1),
    ("fuel S12", "fuel", "s12", 0),
    ("water D1", "water", "D", 0), ("water D2", "water", "D", 1),
    ("water Sa1", "water", "sa", 0), ("water Sa2", "water", "sa", 1),
    ("water S12", "water", "s12", 0),
]
NP = len(PARAMS)
LABELS = [p[0] for p in PARAMS]


def nu_bar() -> float:
    return float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])


PHI_KEY = "anl.bol.phi_th.trap_vol_avg.axial_avg"


def trap_mean_flux() -> float:
    """Conventional thermal flux, mean over the trap (1/cm2/s), read by name
    from Chapter 10's hand-over (companion/ch10/expected)."""
    path = os.path.join(os.path.dirname(HERE), "ch10", "expected",
                        "trap_flux_handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)["fluxes"][PHI_KEY]["value"])


def slab_spec() -> dict:
    """A-320: half slab from the trap centre (reflective) outwards."""
    return R("ch17.slab")


def transverse_b2() -> float:
    s = slab_spec()
    return (math.pi / s["height_ext_cm"]) ** 2 + (math.pi / s["width_ext_cm"]) ** 2


def base_constants() -> dict:
    """Two-group constants (EIR) of the fuel row and of water."""
    s = slab_spec()
    D1, D2, sa1, sa2, nsf1, nsf2, s12 = R("hrr_xs2g." + s["fuel_row"])[:7]
    w = R("hrr_xs2g.water")
    return {"fuel": {"D": [D1, D2], "sa": [sa1, sa2], "nsf": [nsf1, nsf2], "s12": [s12]},
            "water": {"D": [w[0], w[1]], "sa": [w[2], w[3]], "nsf": [0.0, 0.0],
                      "s12": [w[4]]}}


def constants(factors=None) -> dict:
    """Constants with parameter j multiplied by factors[j]."""
    c = base_constants()
    c = {k: {f: list(v) for f, v in m.items()} for k, m in c.items()}
    if factors is not None:
        for (lab, mat, fld, g), f in zip(PARAMS, factors):
            c[mat][fld][g] *= f
    return c


def mats(c: dict, dsa2_trap: float = 0.0):
    nu = nu_bar()
    f, w = c["fuel"], c["water"]
    fuel = m11.two_group("fuel", f["D"][0], f["D"][1], f["sa"][0], f["sa"][1],
                         f["s12"][0], f["nsf"][0], f["nsf"][1],
                         f["nsf"][0] / nu, f["nsf"][1] / nu)
    water = m11.two_group("water", w["D"][0], w["D"][1], w["sa"][0], w["sa"][1],
                          w["s12"][0])
    trap = m11.two_group("trap", w["D"][0], w["D"][1], w["sa"][0],
                         w["sa"][1] + dsa2_trap, w["s12"][0])
    return fuel, water, trap


def mesh(factors=None, dsa2_trap: float = 0.0, h: float | None = None,
         regions=None):
    """Half slab: trap water (half width), fuel, water reflector; transverse
    buckling of the two other directions (A-320)."""
    s = slab_spec()
    h = s["mesh_cm"] if h is None else h
    fuel, water, trap = mats(constants(factors), dsa2_trap)
    widths = (s["trap_half_cm"], s["fuel_cm"], s["reflector_cm"]) if regions is None else regions
    regs = [(widths[0], max(1, round(widths[0] / h)), trap),
            (widths[1], max(1, round(widths[1] / h)), fuel),
            (widths[2], max(1, round(widths[2] / h)), water)]
    msh = m11.slab_mesh(regs, bc=("reflect", "zero"))
    msh.bz2 = transverse_b2()
    return msh


def solve(factors=None, dsa2_trap: float = 0.0, adjoint: bool = True, h=None,
          regions=None) -> dict:
    msh = mesh(factors, dsa2_trap, h, regions)
    sol = m11.solve(msh, adjoint_too=adjoint)
    return sol


def region_mask(msh, name: str) -> np.ndarray:
    names = [m.name for m in msh.mats]
    im = msh.imat.ravel()
    return im == names.index(name)


def response_vectors(sol: dict):
    """h1: thermal flux summed over the trap cells, divided by the trap width
    (average thermal flux in the trap); h2: fission rate (nu Sigma_f / nu-bar,
    volume-integrated). R = <h1, phi>/<h2, phi> = trap thermal flux per unit
    fission rate per cm2 of slab face."""
    msh = sol["mesh"]
    n = msh.n
    V = msh.volumes()
    trap = region_mask(msh, "trap")
    h1 = np.zeros(2 * n)
    h1[n:][trap] = V[trap] / V[trap].sum()
    nu = nu_bar()
    h2 = np.zeros(2 * n)
    im = msh.imat.ravel()
    for g in range(2):
        nsf = np.array([msh.mats[i].nsf[g] for i in im])
        h2[g * n:(g + 1) * n] = nsf / nu * V
    return h1, h2


def trap_ratio(sol: dict) -> float:
    h1, h2 = response_vectors(sol)
    return model.ratio_value(sol["phi"], h1, h2)


# ------------------------------------------------- operator derivatives

def operator_derivatives(eps: float = 1e-4, dsa2_trap: float = 0.0):
    """p dA/dp and p dF/dp for each parameter, by central differences of the
    assembled operators (the face conductances are harmonic means of D, so
    A is not linear in D); also p dh2/dp for the fission-rate weight."""
    out = []
    for j in range(NP):
        fp = np.ones(NP)
        fm = np.ones(NP)
        fp[j] += eps
        fm[j] -= eps
        Ap, Fp = m11.operators(mesh(fp, dsa2_trap))
        Am, Fm = m11.operators(mesh(fm, dsa2_trap))
        dA = (Ap - Am) / (2 * eps)
        dF = (Fp - Fm) / (2 * eps)
        sp_ = {"A": Ap, "F": Fp, "mesh": mesh(fp, dsa2_trap)}
        sm_ = {"A": Am, "F": Fm, "mesh": mesh(fm, dsa2_trap)}
        _, h2p = response_vectors(sp_)
        _, h2m = response_vectors(sm_)
        out.append({"dA": dA, "dF": dF, "dh2": (h2p - h2m) / (2 * eps)})
    return out


@functools.lru_cache(maxsize=None)
def base():
    sol = solve()
    return sol


@functools.lru_cache(maxsize=None)
def derivs():
    return operator_derivatives()


def sens_k(sol=None, der=None) -> np.ndarray:
    sol = base() if sol is None else sol
    der = derivs() if der is None else der
    return np.array([model.k_sens(sol, d["dA"], d["dF"]) for d in der])


def sens_ratio(sol=None, der=None):
    """GPT sensitivities of the trap ratio: (total, direct, indirect) arrays."""
    sol = base() if sol is None else sol
    der = derivs() if der is None else der
    h1, h2 = response_vectors(sol)
    s = model.ratio_source(sol["phi"], h1, h2)
    gam, mu = model.gpt_adjoint(sol, s)
    rows = [model.ratio_sens(sol, gam, h1, h2, d["dA"], d["dF"], None, d["dh2"])
            for d in der]
    return np.array(rows), gam


def direct_sens(response, eps: float = 0.01, **kw) -> np.ndarray:
    """Central-difference relative sensitivities by re-solving (12 x 2 solves)."""
    out = []
    for j in range(NP):
        fp = np.ones(NP)
        fm = np.ones(NP)
        fp[j] += eps
        fm[j] -= eps
        rp = response(solve(fp, adjoint=False, **kw))
        rm = response(solve(fm, adjoint=False, **kw))
        r0 = response(solve(None, adjoint=False, **kw))
        out.append((rp - rm) / (2 * eps * r0))
    return np.array(out)


# ------------------------------------------------- covariance (A-321)

def thermal_shares() -> dict:
    """Shares of the thermal absorption of the LEU plate cell (flat flux,
    Chapter 9's thermal cell, A-160): U-235 fission, U-235 capture, U-238,
    aluminium (meat, clad, extra), water (water and extra)."""
    c9 = load(9, "common")
    folder = os.path.dirname(c9.__file__)      # it imports its Monte Carlo
    if folder not in sys.path:                 # module inside a function
        sys.path.append(folder)
    meat = c9.meat_anl("leu")
    tr = c9.thermal_regions(meat)
    w, sa = tr["widths"], tr["sa"]
    g3 = c9.xs3g("leu")[2]
    sa5, sf5, sa8 = g3[0], g3[1], g3[2]
    u5 = meat["N5"] * sa5 * w[0]
    u8 = meat["N8"] * sa8 * w[0]
    al_meat = (sa[0] - tr["sa_u"]) * w[0]
    clad = sa[1] * w[1]
    water = sa[2] * w[2]
    vw, va = c9.extra_vf()
    sa_w = sa[2]
    x_w = vw * sa_w * w[3]
    x_al = sa[3] * w[3] - x_w
    tot = u5 + u8 + al_meat + clad + water + sa[3] * w[3]
    return {"U-235 fission": u5 * (sf5 / sa5) / tot,
            "U-235 capture": u5 * (1 - sf5 / sa5) / tot,
            "U-238": u8 / tot, "Al": (al_meat + clad + x_al) / tot,
            "water": (water + x_w) / tot}


def components() -> list[dict]:
    """Independent uncertainty components (relative 1 sd) and the
    parameters each one moves, with the relative Jacobian entries
    d ln p / d ln component (A-321). Tag a = Appendix C data, c = teaching."""
    nx = data.nuclear()["neutron_xs"]
    n = nx["nuclides"]
    nu = nx["fission"]["U-235"]["nu_bar_thermal"]
    u = {
        "nu-bar U-235 (th)": nu["std2017_unc"] / nu["std2017"],
        "sigma_f U-235 (th)": n["U-235"]["sigma_f"]["std2017_unc"] / n["U-235"]["sigma_f"]["std2017"],
        "sigma_g U-235 (th)": n["U-235"]["sigma_g"]["std2017_unc"] / n["U-235"]["sigma_g"]["std2017"],
        "sigma_g U-238 (th)": n["U-238"]["sigma_g"]["atlas_unc"] / n["U-238"]["sigma_g"]["atlas"],
        "sigma_g Al-27 (th)": n["Al-27"]["sigma_g"]["unc"] / n["Al-27"]["sigma_g"]["value"],
        "sigma_g H-1 (th)": n["H-1"]["sigma_g"]["unc"] / n["H-1"]["sigma_g"]["value"],
        "I_f U-235": n["U-235"]["I_f"]["unc"] / n["U-235"]["I_f"]["value"],
    }
    sh = thermal_shares()
    t = R("ch17.teaching_unc")
    comps = [
        {"name": "nu-bar U-235 (th)", "tag": "a", "u": u["nu-bar U-235 (th)"],
         "J": {"fuel nSf1": 1.0, "fuel nSf2": 1.0}},
        {"name": "sigma_f U-235 (th)", "tag": "a", "u": u["sigma_f U-235 (th)"],
         "J": {"fuel nSf2": 1.0, "fuel Sa2": sh["U-235 fission"]}},
        {"name": "sigma_g U-235 (th)", "tag": "a", "u": u["sigma_g U-235 (th)"],
         "J": {"fuel Sa2": sh["U-235 capture"]}},
        {"name": "sigma_g U-238 (th)", "tag": "a", "u": u["sigma_g U-238 (th)"],
         "J": {"fuel Sa2": sh["U-238"]}},
        {"name": "sigma_g Al-27 (th)", "tag": "a", "u": u["sigma_g Al-27 (th)"],
         "J": {"fuel Sa2": sh["Al"]}},
        {"name": "sigma_g H-1 (th)", "tag": "a", "u": u["sigma_g H-1 (th)"],
         "J": {"fuel Sa2": sh["water"], "water Sa2": 1.0}},
        {"name": "I_f U-235 (epithermal fission)", "tag": "a", "u": u["I_f U-235"],
         "J": {"fuel nSf1": 1.0}},
        {"name": "fast absorption of fuel", "tag": "c", "u": t["fuel_sa1"],
         "J": {"fuel Sa1": 1.0}},
        {"name": "H slowing-down (common)", "tag": "c", "u": t["s12_common"],
         "J": {"fuel S12": 1.0, "water S12": 1.0}},
        {"name": "fuel S12 (own)", "tag": "c", "u": t["s12_own"], "J": {"fuel S12": 1.0}},
        {"name": "water S12 (own)", "tag": "c", "u": t["s12_own"], "J": {"water S12": 1.0}},
        {"name": "fast transport (common)", "tag": "c", "u": t["d_common"],
         "J": {"fuel D1": 1.0, "water D1": 1.0}},
        {"name": "fuel D1 (own)", "tag": "c", "u": t["d_own"], "J": {"fuel D1": 1.0}},
        {"name": "water D1 (own)", "tag": "c", "u": t["d_own"], "J": {"water D1": 1.0}},
        {"name": "thermal transport (common)", "tag": "c", "u": t["d_common"],
         "J": {"fuel D2": 1.0, "water D2": 1.0}},
        {"name": "fuel D2 (own)", "tag": "c", "u": t["d_own"], "J": {"fuel D2": 1.0}},
        {"name": "water D2 (own)", "tag": "c", "u": t["d_own"], "J": {"water D2": 1.0}},
        {"name": "water fast absorption", "tag": "c", "u": t["water_sa1"],
         "J": {"water Sa1": 1.0}},
    ]
    return comps


def jacobian(comps=None) -> np.ndarray:
    comps = components() if comps is None else comps
    J = np.zeros((NP, len(comps)))
    for c, comp in enumerate(comps):
        for lab, v in comp["J"].items():
            J[LABELS.index(lab), c] = v
    return J


@functools.lru_cache(maxsize=None)
def covariance() -> np.ndarray:
    """Relative covariance of the twelve parameters: J diag(u^2) J^T (a
    sandwich of independent components, Eq. cov-components)."""
    comps = components()
    J = jacobian(comps)
    U = np.diag([c["u"] ** 2 for c in comps])
    return J @ U @ J.T


# ------------------------------------------------- the fission-rate nu-bar
# The response R_t = trap flux per FISSION divides by the fission rate
# <Sigma_f, phi> = <nu Sigma_f / nu-bar, phi>.  The slab operator only sees
# nu Sigma_f, but the fission-rate weight also contains nu-bar itself.  A
# change of nu-bar moves nu Sigma_f (in F) and, by the same fraction, the
# divisor nu-bar of the weight, so it leaves Sigma_f (and the weight) alone.
# We keep the twelve slab parameters and add a thirteenth input of the
# response only: the relative change of nu-bar in the weight, x_13.  Its
# sensitivities are S_k = 0 and S_R = +1 (R is proportional to nu-bar at
# fixed nu Sigma_f and flux); its covariance comes from the same nu-bar
# component as nu Sigma_f1, nu Sigma_f2 (J entry 1).

NU_LABEL = "nu-bar (fission rate)"
LABELS_EXT = LABELS + [NU_LABEL]
NP_EXT = NP + 1


def jacobian_ext(comps=None) -> np.ndarray:
    comps = components() if comps is None else comps
    J = jacobian(comps)
    row = np.zeros((1, len(comps)))
    row[0, [c["name"] for c in comps].index("nu-bar U-235 (th)")] = 1.0
    return np.vstack([J, row])


@functools.lru_cache(maxsize=None)
def covariance_ext() -> np.ndarray:
    """13 x 13 relative covariance: the twelve parameters and the nu-bar
    of the fission-rate weight."""
    comps = components()
    J = jacobian_ext(comps)
    U = np.diag([c["u"] ** 2 for c in comps])
    return J @ U @ J.T


def ext(S, last: float = 0.0) -> np.ndarray:
    """Append the sensitivity to the fission-rate nu-bar (0 for every
    response except R_t, for which it is +1)."""
    return np.append(np.asarray(S, float), last)


def sens_k_ext() -> np.ndarray:
    return ext(sens_k(), 0.0)


def sens_ratio_ext() -> np.ndarray:
    """Total S_R over the thirteen inputs."""
    return ext(sens_ratio()[0][:, 0], 1.0)


def nubar_weight_factors(F, kind: str, seed: int,
                         scale: float = 1.0) -> np.ndarray:
    """For sampled parameter factors F (n x 12), draw the matching factor
    of the fission-rate nu-bar from its conditional distribution given the
    twelve (normal, or normal in the logarithms for lognormal factors).
    A separate random stream keeps the twelve-parameter draws unchanged."""
    F = np.asarray(F, float)
    Ce = covariance_ext() * scale ** 2
    if kind == "normal":
        G, X = Ce, F - 1.0
        mu = np.zeros(NP_EXT)
    else:
        G = np.log1p(Ce)
        mu = -np.diag(G) / 2
        X = np.log(F) - mu[:NP]
    G11, g12, g22 = G[:NP, :NP], G[:NP, NP], G[NP, NP]
    b = np.linalg.solve(G11, g12)
    cvar = max(g22 - float(g12 @ b), 0.0)
    rng = np.random.default_rng(seed)
    y = mu[NP] + X @ b + math.sqrt(cvar) * rng.standard_normal(len(F))
    return 1.0 + y if kind == "normal" else np.exp(y)


def fmt_pct(x: float, d: int = 3) -> str:
    return f"{100 * x:.{d}f}"
