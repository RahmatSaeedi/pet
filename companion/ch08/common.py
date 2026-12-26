"""Chapter 8 shared inputs: data access, moderators, the HRR-like mixture,
and the ultra-fine spectrum calculation used by several examples.

Every number comes from data/*.yml through homayoun.data:
  endf_ch08 (this chapter, ENDF/B-VIII.0 group tables of the moderators),
  neutron_xs (Ch 6: thermal constants, U-238 resonances, U-235 PFNS, nu),
  diffusion_data (Ch 7: Lamarsh tables), hrr.* and slowing08.* (register).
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
import model  # noqa: E402  (companion/ch08/model.py)

MASS_NUMBER = {"H-1": 1, "H-2": 2, "Be-9": 9, "C-12": 12, "O-16": 16,
               "Al-27": 27, "U-235": 235, "U-238": 238}


def _mass_ratios() -> dict:
    """Kinematic mass ratio A = M/m_n (D-902): atomic mass from the AME2020
    mass excess divided by the neutron mass (CODATA 2018). Graphite is natural
    carbon: CIAAW atomic weight / m_n, as in Chapter 6."""
    u = data.constant("u_c2_MeV")
    mn = data.constant("m_n_c2_MeV") / u
    out = {}
    for nuc, a in MASS_NUMBER.items():
        if nuc == "C-12":
            out[nuc] = float(data.nuclear()["atomic_weight"]["C"]["value"]) / mn
        else:
            out[nuc] = (a + data.mass_excess(nuc) / u) / mn
    return out


MASS_RATIO = _mass_ratios()


# ------------------------------------------------------------- raw data
def endf():
    return data.nuclear()["endf_ch08"]


def bounds() -> np.ndarray:
    return np.array(endf()["group_bounds_eV"], float)


def xs_table(nuc: str, kind: str = "elastic_b") -> np.ndarray:
    return np.array(endf()["nuclides"][nuc][kind], float)


def xs_func(nuc: str, kind: str = "elastic_b"):
    """Step function sigma(E) in barns from the 81-group ENDF table."""
    b = bounds()
    v = xs_table(nuc, kind)

    def f(E):
        E = np.asarray(E, float)
        i = np.clip(np.searchsorted(b, E, side="right") - 1, 0, len(v) - 1)
        return v[i]
    return f


def nx(nuc: str) -> dict:
    return data.nuclear()["neutron_xs"]["nuclides"][nuc]


def nxv(nuc: str, key: str) -> float:
    return float(nx(nuc)[key]["value"])


def molar_mass(nuc: str) -> float:
    """g/mol from the AME2020 mass excess: A + Delta/(u c^2)."""
    A = MASS_NUMBER[nuc]
    return A + data.mass_excess(nuc) / data.constant("u_c2_MeV")


def u238_resonances(e_max: float = 1000.0):
    r = data.nuclear()["neutron_xs"]["resonances"]["U-238"]
    rows = [(float(E), float(Gn), float(Gg)) for E, J, Gn, Gg in r["rows"] if 0 < E < e_max]
    return rows, float(r["AWR"]), float(r["scattering_radius_fm"])


def pfns():
    p = data.nuclear()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    return np.array(p["E_eV"], float), np.array(p["chi_per_eV"], float)


def nu_bar() -> float:
    return float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])


def lamarsh(table: str, mod: str) -> dict:
    return data.nuclear()["diffusion_data"][table][mod]


def maxwell_factor(T: float) -> float:
    """(sqrt(pi)/2) sqrt(T0/T): Maxwellian average of a 1/v cross section."""
    T0 = float(data.nuclear()["neutron_xs"]["conventions"]["T0_K"]["value"])
    return math.sqrt(math.pi) / 2.0 * math.sqrt(T0 / T)


# ------------------------------------------------------------ moderators
MODERATORS = {
    # name: (Lamarsh key, Ch 7 elements key, [(nuclide, atoms per molecule)])
    "H2O": ("H2O", "H2O", [("H-1", 2), ("O-16", 1)]),
    "D2O": ("D2O", "D2O", [("H-2", 2), ("O-16", 1)]),
    "Be": ("Be", "Be", [("Be-9", 1)]),
    "graphite": ("graphite", "C", [("C-12", 1)]),
}
THERMAL_KEY = {"H-1": "H-1", "H-2": "H-2", "O-16": "O-16", "Be-9": "Be-9", "C-12": "C"}


def moderator(name: str) -> dict:
    """Number densities (1/cm3) of each nuclide of a moderator at the Lamarsh
    Table 5.2 density, with the molar mass of Lamarsh Table II.3."""
    lk, ek, comp = MODERATORS[name]
    rho = float(lamarsh("moderators_20C", lk)["density"])
    M = float(lamarsh("elements_2200", ek)["M"])
    Nm = model.number_density(rho, M)
    return {"rho": rho, "M": M, "N_molecule": Nm,
            "nuclides": [(n, k * Nm) for n, k in comp]}


def macro_scatter(comp, E):
    """Total macroscopic elastic cross section of a composition at E (1/cm)."""
    return sum(N * model.BARN * xs_func(n)(E) for n, N in comp)


def age_integrand(comp, extra=None):
    """D/(xi Sigma_s) (cm^2) at energies E (array) for a composition.

    comp: [(nuclide, N)] with ENDF group tables; extra: optional list of
    (A, Sigma_s macroscopic constant) for nuclides without tables."""
    fs = [(xs_func(n), N, MASS_RATIO[n]) for n, N in comp]

    def f(E):
        E = np.asarray(E, float)
        tr = np.zeros_like(E)
        xs = np.zeros_like(E)
        for fn, N, A in fs:
            s = N * model.BARN * fn(E)
            tr += s * (1.0 - model.mu0_lab(A))
            xs += s * model.xi(A)
        for A, S in (extra or []):
            tr += S * (1.0 - model.mu0_lab(A))
            xs += S * model.xi(A)
        return 1.0 / (3.0 * tr * xs)
    return f


AGE_TOP = 2.0e7


def age_table(comp, extra=None, E_low: float = 0.1, n: int = 20000):
    """Cumulative age G(E) = int_E^{20 MeV} D/(xi Sigma_s) dE'/E' on a grid."""
    u = np.linspace(0.0, math.log(AGE_TOP / E_low), n + 1)
    E = AGE_TOP * np.exp(-u)
    y = age_integrand(comp, extra)(E)
    G = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(u))])
    return E[::-1], G[::-1]                       # increasing E


def age_from(Etab, Gtab, E0, E_cut):
    """tau(E0 -> E_cut) from the cumulative table."""
    return float(np.interp(E_cut, Etab, Gtab) - np.interp(E0, Etab, Gtab))


def mean_age(comp, E_cut: float, extra=None, table=None) -> float:
    """Age from the U-235 thermal fission spectrum (Ch 6 PFNS) down to E_cut."""
    Etab, Gtab = table if table is not None else age_table(comp, extra)
    E, chi = pfns()
    m = (E > E_cut) & (E <= AGE_TOP)
    Gc = np.interp(E_cut, Etab, Gtab)
    tau = Gc - np.interp(E[m], Etab, Gtab)
    w = chi[m]
    Em = E[m]
    return float(np.trapezoid(w * tau, Em) / np.trapezoid(w, Em))


# ------------------------------------------------- HRR-like mixture (c)
def cell_volume_cm3() -> float:
    a, b = [float(x) for x in str(data.reg("hrr.pitch")).split("x")]
    return a / 10.0 * b / 10.0 * float(data.reg("hrr.active_height")) / 10.0


def mixture(water_fraction: float | None = None) -> dict:
    """Number densities (1/cm3) of the homogenised HRR-like LEU cell (A-140).

    Densities of water (20 C) and Al are Chapter 6's NIST values (materials06).

    If water_fraction is given, the Al fraction is raised to keep water + Al
    = the base sum (WE 8-9 mismatch case); uranium is unchanged."""
    fw0 = float(data.reg("slowing08.water_fraction"))
    fa0 = float(data.reg("slowing08.al_fraction"))
    fw = fw0 if water_fraction is None else water_fraction
    fa = fa0 + (fw0 - fw)
    V = cell_volume_cm3()
    m5 = float(data.reg("hrr.u235_per_standard"))
    enr = float(data.reg("hrr.enrichment")) / 100.0
    m8 = m5 * (1.0 - enr) / enr
    NA = data.constant("NA_per_mol")
    Nw = model.number_density(float(data.reg("materials06.water_density_20C")),
                              float(lamarsh("elements_2200", "H2O")["M"])) * fw
    Nal = model.number_density(float(data.reg("materials06.density_Al")),
                               float(lamarsh("elements_2200", "Al")["M"])) * fa
    return {"H-1": 2 * Nw, "O-16": Nw, "Al-27": Nal,
            "U-235": m5 / molar_mass("U-235") * NA / V,
            "U-238": m8 / molar_mass("U-238") * NA / V,
            "fw": fw, "fa": fa, "V": V}


def dilution_u238(mix: dict, E: float = 1.0) -> float:
    """Moderator + Al scattering per U-238 atom (barns) at energy E."""
    return (mix["H-1"] * float(xs_func("H-1")(E)) + mix["O-16"] * float(xs_func("O-16")(E))
            + mix["Al-27"] * nxv("Al-27", "sigma_s_free")) / mix["U-238"]


def thermal_constants(mix: dict, T: float) -> dict:
    """One Maxwellian thermal group at T (Ch 6 thermal data, Westcott g)."""
    mf = maxwell_factor(T)
    sa = (mix["H-1"] * nxv("H-1", "sigma_g") * nxv("H-1", "g_g")
          + mix["O-16"] * nxv("O-16", "sigma_g") * nxv("O-16", "g_g")
          + mix["Al-27"] * nxv("Al-27", "sigma_g") * nxv("Al-27", "g_g")
          + mix["U-238"] * nxv("U-238", "sigma_g") * nxv("U-238", "g_g")
          + mix["U-235"] * (nxv("U-235", "sigma_g") * nxv("U-235", "g_g")
                            + nxv("U-235", "sigma_f") * nxv("U-235", "g_f")))
    sf = mix["U-235"] * nxv("U-235", "sigma_f") * nxv("U-235", "g_f")
    return {"sig_a": sa * model.BARN * mf, "nu_sig_f": nu_bar() * sf * model.BARN * mf,
            "sig_f": sf * model.BARN * mf}


def mesh_for_mixture(E_top: float = 2.0e7):
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    split = float(data.reg("slowing08.mesh_split_eV"))
    return model.make_mesh(E_top, Ec, [(split, float(data.reg("slowing08.mesh_du_coarse"))),
                                       (Ec, float(data.reg("slowing08.mesh_du_fine")))])


def spectrum(mix: dict, T: float | None, u=None, E_top: float = 2.0e7,
             with_235: bool = True, res_emax: float = 1000.0):
    """Ultra-fine slowing-down solution of the mixture with a fission source.

    Returns a dict with mesh, energies, phi per unit lethargy, q, rates,
    scatterers, absorption and fission arrays (macroscopic)."""
    if u is None:
        u = mesh_for_mixture(E_top)
    lo, hi = u[:-1], u[1:]
    E = E_top * np.exp(-0.5 * (lo + hi))
    El, Eh = E_top * np.exp(-hi), E_top * np.exp(-lo)
    res, awr, R = u238_resonances(res_emax)
    cap8, el8, sp8 = model.slbw(E, res, awr, R, T)
    Ef, chi = pfns()
    # source per bin = integral of chi over the bin
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (chi[1:] + chi[:-1]) * np.diff(Ef))])
    src = np.interp(Eh, Ef, cum) - np.interp(El, Ef, cum)
    src = src / src.sum()
    sc = [(MASS_RATIO["H-1"], mix["H-1"] * model.BARN * xs_func("H-1")(E)),
          (MASS_RATIO["O-16"], mix["O-16"] * model.BARN * xs_func("O-16")(E)),
          (MASS_RATIO["Al-27"], np.full(len(E), mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free"))),
          (MASS_RATIO["U-238"], mix["U-238"] * model.BARN * el8)]
    E0 = float(data.nuclear()["neutron_xs"]["conventions"]["E0_eV"]["value"])
    v = np.sqrt(E0 / E)
    sa = (mix["H-1"] * model.BARN * xs_func("H-1", "capture_b")(E)
          + mix["O-16"] * model.BARN * xs_func("O-16", "capture_b")(E)
          + mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_g") * v
          + mix["U-238"] * model.BARN * cap8)
    sf = np.zeros(len(E))
    if with_235:
        sf = mix["U-235"] * model.BARN * nxv("U-235", "sigma_f") * v
        sa = sa + sf + mix["U-235"] * model.BARN * nxv("U-235", "sigma_g") * v
    phi, q, rate = model.slowing_down(u, sc, sa, src)
    return {"u": u, "E": E, "El": El, "Eh": Eh, "phi": phi, "q": q, "rate": rate,
            "sc": sc, "sig_a": sa, "sig_f": sf, "src": src, "cap8": cap8,
            "el8": el8, "du": hi - lo, "E_top": E_top}
