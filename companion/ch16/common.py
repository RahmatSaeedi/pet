"""Chapter 16 shared inputs: every data key the programs use, in one place.

Two teaching problems run through the chapter:
  * the HRR plate cell (ANL half cell meat | clad | water | extra, IAEA-
    TECDOC-233 App. F-1) with a three-group TEACHING library (A-300)
    assembled from published benchmark group data (ANL three-group U data,
    ANL water D and Sigma_a, EIR five-group water transfers collapsed with
    an infinite-water spectrum (A-301), Chapter 9's thermal group, ENDF/B-
    VIII.0 nu-bar) — a library for learning the methods, not a design
    library;
  * a 1-D two-group slab "row through the flux trap" (A-302) with the EIR
    two-group constants of Chapter 10 (TECDOC-233 App. F-3).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch16/model.py)


def reg(path: str):
    return data.reg(path)


def nd16() -> dict:
    """Chapter 16 nuclear-data overlay (data/nuclear.d/ch16.yml)."""
    return data.nuclear()["data_ch16"]


# ------------------------------------------------------------- nuclear data
def nx() -> dict:
    return data.nuclear()["neutron_xs"]


def u238_rows() -> list:
    return nx()["resonances"]["U-238"]["rows"]


def u238_awr() -> float:
    return float(nx()["resonances"]["U-238"]["AWR"])


def u238_radius_fm() -> float:
    return float(nx()["resonances"]["U-238"]["scattering_radius_fm"])


def kb() -> float:
    return float(data.constant("k_B_eV_per_K"))


def pfns():
    p = nx()["fission"]["U-235"]["pfns_thermal"]
    return np.array(p["E_eV"], float), np.array(p["chi_per_eV"], float)


def chi_fraction(e_lo: float, e_hi: float) -> float:
    """Fraction of the U-235 thermal PFNS between e_lo and e_hi (eV)."""
    e, c = pfns()
    tot = np.trapezoid(c, e)
    m = (e >= e_lo) & (e <= e_hi)
    ee = np.concatenate([[e_lo], e[m], [e_hi]])
    cc = np.interp(ee, e, c)
    return float(np.trapezoid(cc, ee) / tot)


def nu_at(nuclide: str, e_ev: float) -> float:
    """ENDF/B-VIII.0 total nu-bar (MF1/MT452), lin-lin, from the overlay."""
    t = nd16()["nu_bar"][nuclide]
    return float(np.interp(e_ev, t["E_eV"], t["nu"]))


# ------------------------------------------------------------- the plate cell
BOUNDS_3G = [1.0e7, 5.53e3, 0.625, 0.0]         # ANL three-group set (eV)


def cell_widths() -> list:
    return list(reg("hrr_lattice.cell_half_widths_cm"))


def _awr(nuc: str) -> float:
    c9 = load(9, "common")
    return c9.awr(nuc)


def water_5g_spectrum() -> dict:
    """Infinite-water five-group EIR spectrum with a fission source split by
    the PFNS over the EIR bounds (A-301)."""
    b = reg("hrr_xs2g.five_group_bounds_eV")
    sa = np.array(reg("hrr_xs2g.water_5g_sa"))
    S = np.zeros((5, 5))
    for g, h, v in reg("hrr_xs2g.water_5g_scatter"):
        S[g - 1, h - 1] = v
    chi = np.array([chi_fraction(b[g + 1], b[g]) for g in range(5)])
    chi[0] += 1.0 - chi.sum()          # PFNS tail above 10 MeV into group 1
    rem = sa + S.sum(axis=1)
    A = np.diag(rem) - S.T
    phi = np.linalg.solve(A, chi)
    return {"phi": phi, "S": S, "sa": sa, "chi": chi, "bounds": b}


def water_transfers_3g() -> np.ndarray:
    """Water transfer matrix on the ANL three groups (G1 = EIR 1+2,
    G2 = EIR 3, G3 = EIR 4+5), collapsed with the infinite-water spectrum."""
    w = water_5g_spectrum()
    phi, S = w["phi"], w["S"]
    groups = [[0, 1], [2], [3, 4]]
    T = np.zeros((3, 3))
    for G, src in enumerate(groups):
        pg = phi[src].sum()
        for H, dst in enumerate(groups):
            if G == H:
                continue
            T[G, H] = sum(S[a, b] * phi[a] for a in src for b in dst) / pg
    return T


def cell_library() -> dict:
    """Three-group teaching library of the four half-cell regions (A-300).
    Returns MGMat objects and the ingredients printed by the lessons."""
    c9 = load(9, "common")
    # Chapter 9 imports its `montecarlo` module inside a function. A program of
    # another chapter may have reset sys.path since, so name the folder again.
    ch9 = os.path.join(os.path.dirname(HERE), "ch09")
    if ch9 not in sys.path:
        sys.path.append(ch9)
    meat = c9.meat_anl("leu")
    on = c9.other_n()
    xs3 = c9.xs3g("leu")                           # [g][sa5, sf5, sa8, sf8] (b)
    th = c9.thermal_regions(meat, "leu")           # Ch 9 thermal group (A-160)
    BARN = 1.0                                     # atom densities in 1e24/cm3
    du = [math.log(BOUNDS_3G[0] / BOUNDS_3G[1]), math.log(BOUNDS_3G[1] / BOUNDS_3G[2])]
    # nu-bar per group (A-300): U-235 at 1 MeV, 1 eV, thermal; U-238 at 2 MeV
    nu5 = [nu_at("U-235", 1.0e6), nu_at("U-235", 1.0), nu_at("U-235", 0.0253)]
    nu8 = nu_at("U-238", 2.0e6)
    # scattering (free-atom potential values, transport corrected) in G1, G2
    s_al = float(nx()["nuclides"]["Al-27"]["sigma_s_free"]["value"])
    s_u = c9.sigma_pot_u()
    xi_al, xi_u = (load(9, "model").xi(_awr(n)) for n in ("Al-27", "U-238"))
    mu_al, mu_u = 2.0 / (3.0 * _awr("Al-27")), 2.0 / (3.0 * _awr("U-238"))
    # Al absorption in G1, G2 from the Atlas I_g split into its 1/v part
    s0_al = float(nx()["nuclides"]["Al-27"]["sigma_g"]["value"])
    ig_al = float(nx()["nuclides"]["Al-27"]["I_g"]["value"])
    one_v = lambda e1, e2: 2.0 * s0_al * math.sqrt(0.0253) * (1 / math.sqrt(e1) - 1 / math.sqrt(e2))
    sa_al = [(ig_al - one_v(0.5, 1e12)) / du[0], one_v(0.625, 5.53e3) / du[1]]
    # water
    dw = reg("hrr_xs2g.anl_water_3g")
    D_w = dw[:3]
    sa_w = dw[3:]
    T_w = water_transfers_3g()
    chi1 = chi_fraction(5.53e3, 1.0e8)
    chi = np.array([chi1, 1.0 - chi1, 0.0])

    def region(name, sa, str_, trans, nusf, ch):
        G = 3
        scat = np.array(trans, float)
        for g in range(G):
            scat[g, g] = str_[g] - sa[g] - (scat[g].sum() - scat[g, g])
        return model.mgmat(name, str_, scat, nusf, ch)

    # ---- meat (U-235, U-238, Al): groups 1, 2 from ANL, group 3 from Ch 9
    N5, N8, NAl = meat["N5"], meat["N8"], meat["NAl"]
    sa_m = [N5 * xs3[g][0] + N8 * xs3[g][2] + NAl * sa_al[g] for g in range(2)] + [th["sa"][0]]
    nusf_m = [nu5[g] * N5 * xs3[g][1] + nu8 * N8 * xs3[g][3] for g in range(2)] + [th["nusf"]]
    ss_m = NAl * s_al * (1 - mu_al) + (N5 + N8) * s_u * (1 - mu_u)
    rem_m = [(NAl * s_al * xi_al + (N5 + N8) * s_u * xi_u) / du[g] for g in range(2)]
    str_m = [sa_m[0] + ss_m, sa_m[1] + ss_m, th["st"][0]]
    tr_m = [[0, rem_m[0], 0], [0, 0, rem_m[1]], [0, 0, 0]]
    meat_m = region("meat", sa_m, str_m, tr_m, nusf_m, chi)
    # ---- clad (Al)
    NAc = on["NAl_clad"]
    sa_c = [NAc * sa_al[0], NAc * sa_al[1], th["sa"][1]]
    ss_c = NAc * s_al * (1 - mu_al)
    rem_c = [NAc * s_al * xi_al / du[g] for g in range(2)]
    str_c = [sa_c[0] + ss_c, sa_c[1] + ss_c, th["st"][1]]
    tr_c = [[0, rem_c[0], 0], [0, 0, rem_c[1]], [0, 0, 0]]
    clad_m = region("clad", sa_c, str_c, tr_c, None, None)
    # ---- water: Sigma_tr = 1/(3D) (ANL), Sigma_a (ANL), transfers (EIR collapse)
    str_w = [1.0 / (3.0 * d) for d in D_w]
    str_w[2] = th["st"][2]                                # = 1/(3 D3) (Ch 9)
    sa_w3 = [sa_w[0], sa_w[1], th["sa"][2]]
    water_m = region("water", sa_w3, str_w, T_w, None, None)
    # ---- extra: volume mix of water and clad Al (ANL F-1 Fig. 2)
    vw, va = c9.extra_vf()
    mix = lambda a, b: [vw * x + va * y for x, y in zip(a, b)]
    tr_x = vw * np.asarray(T_w) + va * np.asarray(tr_c, float)
    extra_m = region("extra", mix(sa_w3, sa_c), mix(str_w, str_c), tr_x, None, None)
    return {"meat": meat_m, "clad": clad_m, "water": water_m, "extra": extra_m,
            "nu5": nu5, "nu8": nu8, "chi": chi, "T_w": T_w, "sa_al": sa_al,
            "rem_m": rem_m, "rem_c": rem_c, "N": meat, "du": du,
            "widths": cell_widths()}


def cell_geom(lib: dict, cells=(4, 4, 10, 4)) -> model.SlabGeom:
    """Reflective half cell meat | clad | water | extra (ANL F-1 Fig. 2)."""
    w = lib["widths"]
    regs = [(lib["meat"], w[0], cells[0]), (lib["clad"], w[1], cells[1]),
            (lib["water"], w[2], cells[2]), (lib["extra"], w[3], cells[3])]
    return model.slab_geom(regs, "reflect", "reflect")


def homogenize(geom: model.SlabGeom, phi: np.ndarray) -> model.MGMat:
    """Flux-volume weighted homogenized cell (all groups)."""
    h = geom.widths()
    M = geom.cell_mat
    G = geom.G
    pv = phi * h[:, None]
    st = np.zeros(G); nsf = np.zeros(G); sc = np.zeros((G, G)); chi = np.zeros(G)
    for c in range(geom.n):
        m = geom.mats[M[c]]
        st += m.sig_t * pv[c]
        nsf += m.nu_sig_f * pv[c]
        sc += m.scat * pv[c][:, None]
        chi += m.chi * np.dot(m.nu_sig_f, phi[c]) * h[c]
    tot = pv.sum(axis=0)
    chi = chi / chi.sum() if chi.sum() > 0 else chi
    return model.mgmat("homog", st / tot, sc / tot[:, None], nsf / tot, chi)


def kinf_infinite(m: model.MGMat) -> float:
    """k-infinity of an infinite homogeneous medium (multigroup balance)."""
    A = np.diag(m.sig_t) - m.scat.T
    phi = np.linalg.solve(A, m.chi)
    return float(np.dot(m.nu_sig_f, phi))


# ---------------------------------------------------------- the slab core row
def eir(name: str):
    m10 = load(10, "model")
    if name == "fuel":
        return m10.fuel("fuel", reg("hrr_xs2g.fuel_leu_bu0"))
    return m10.nonfuel(name, reg(f"hrr_xs2g.{name}"))


def core_spec() -> dict:
    """A-302: half slab from the trap centre: trap water, fuel, water
    reflector (cm), transverse buckling (1/cm2)."""
    v = reg("ch16.core_row")
    return {"trap_half": v[0], "fuel": v[1], "refl": v[2], "bperp2": v[3]}


def core_regions():
    s = core_spec()
    return [(eir("water"), s["trap_half"]), (eir("fuel"), s["fuel"]),
            (eir("water"), s["refl"])]


def two_group_mg(m10mat, bperp2: float) -> model.MGMat:
    """Transport form of two-group diffusion constants for the Monte Carlo:
    Sigma_t = 1/(3D), absorption + D B_perp^2 (transverse leakage as an
    absorption), isotropic scattering; chi = (1, 0)."""
    st = [1.0 / (3.0 * m10mat.D1), 1.0 / (3.0 * m10mat.D2)]
    sa = [m10mat.Sa1 + m10mat.D1 * bperp2, m10mat.Sa2 + m10mat.D2 * bperp2]
    scat = [[st[0] - sa[0] - m10mat.S12, m10mat.S12], [0.0, st[1] - sa[1]]]
    return model.mgmat(m10mat.name, st, scat, [m10mat.nSf1, m10mat.nSf2], [1.0, 0.0])


def core_nodes(node_cm: float, bperp2: float | None = None, adf=None):
    """Nodal model of the core row: nodes of width ~node_cm in each region."""
    s = core_spec()
    b2 = s["bperp2"] if bperp2 is None else bperp2
    nodes = []
    for mat, width in core_regions():
        n = max(1, int(round(width / node_cm)))
        for _ in range(n):
            nodes.append(model.node_from_2g(width / n, mat.D1, mat.D2,
                                            mat.Sa1 + mat.D1 * b2, mat.Sa2 + mat.D2 * b2,
                                            mat.S12, mat.nSf1, mat.nSf2))
    return nodes
