"""Chapter 9 shared inputs: every data key in one place, and the HRR plate
cell built from the register (TECDOC-233 F-0, ANL F-1) and the neutron data
of Chapters 6-8 (data/nuclear.d)."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch09/model.py)

FUELS = ["heu", "meu", "leu"]
LABEL = {"heu": "HEU 93%", "meu": "MEU 45%", "leu": "LEU 20%"}


# ----------------------------------------------------------------- nuclear data
def nx() -> dict:
    return data.nuclear()["neutron_xs"]


def xs(nuc: str, key: str) -> float:
    return float(nx()["nuclides"][nuc][key]["value"])


def nu235() -> float:
    return float(nx()["fission"]["U-235"]["nu_bar_thermal"]["value"])


def nu238_fast() -> float:
    return float(data.nuclear()["lattice_ch09"]["U-238"]["nu_bar_2MeV"]["value"])


def mass(nuc: str) -> float:
    a = int(nuc.split("-")[1])
    return model.atomic_mass(a, data.mass_excess(nuc), data.constant("u_c2_MeV"))


def awr(nuc: str) -> float:
    """Atomic weight ratio to the neutron mass."""
    return mass(nuc) / (1.0 + data.mass_excess("n") / data.constant("u_c2_MeV"))


def u238_resonances() -> dict:
    return nx()["resonances"]["U-238"]


def u238_table(t_k: float, e_max: float = 1.0e3):
    r = u238_resonances()
    return model.resonance_table(r["rows"], float(r["AWR"]), t_k,
                                 data.constant("hbar_c_MeVfm"), data.constant("m_n_c2_MeV"),
                                 data.constant("k_B_eV_per_K"), e_max)


def sigma_pot_u() -> float:
    """4 pi a^2 with the ENDF U-238 scattering radius (A-164), barns."""
    a = float(u238_resonances()["scattering_radius_fm"])
    return 4.0 * math.pi * a * a / 100.0


def h_elastic_epi() -> float:
    """H-1 elastic in the resonance range (ENDF/B-VIII.0 1/E group 1-10 eV)."""
    n = data.nuclear()["endf_ch08"]
    b = n["group_bounds_eV"]
    i = b.index(1)
    return float(n["nuclides"]["H-1"]["elastic_b"][i])


def o_elastic_epi() -> float:
    n = data.nuclear()["endf_ch08"]
    i = n["group_bounds_eV"].index(1)
    return float(n["nuclides"]["O-16"]["elastic_b"][i])


def al_sigma_s_epi() -> float:
    return xs("Al-27", "sigma_s_free")


# ----------------------------------------------------------------- register
def reg(path: str):
    return data.reg(path)


def meat_dims_cm() -> tuple[float, float, float]:
    t, w, h = (float(v) / 10.0 for v in reg("hrr.meat").split("x"))
    return t, w, h


def v_meat() -> float:
    t, w, h = meat_dims_cm()
    return model.meat_volume(reg("hrr.plates_standard"), t, w, h)


def spec(fuel: str) -> tuple[float, float, float]:
    """(enrichment wt fraction, g U-235 per SFE, U weight fraction)."""
    if fuel == "leu":
        u = float(reg("hrr.meat_composition").split(",")[1].split("wt%")[0])
        return reg("hrr.enrichment") / 100.0, float(reg("hrr.u235_per_standard")), u / 100.0
    e, m, u = reg(f"hrr_lattice.{fuel}_spec")
    return e / 100.0, float(m), u / 100.0


def meat_from_register(fuel: str) -> dict:
    e, m235, u = spec(fuel)
    return model.meat_densities(m235, e, u, v_meat(), mass("U-235"), mass("U-238"),
                                mass("Al-27"))


def meat_anl(fuel: str) -> dict:
    n5, n8, nal = reg(f"hrr_lattice.meat_{fuel}_N")
    return {"N5": n5, "N8": n8, "NAl": nal}


def other_n() -> dict:
    al, h, o, c = reg("hrr_lattice.other_N")
    return {"NAl_clad": al, "NH": h, "NO": o, "NC": c}


def cell_widths() -> list[float]:
    return list(reg("hrr_lattice.cell_half_widths_cm"))


def extra_vf() -> tuple[float, float]:
    w, a = reg("hrr_lattice.extra_region_vf")
    return w, a


def xs3g(fuel: str):
    return reg(f"hrr_lattice.xs3g_{fuel}")


def anl_kinf(fuel: str) -> float:
    if fuel == "leu":
        return reg("hrr_xs2g.anl_kinf_leu_fresh")
    return reg(f"hrr_lattice.kinf_{fuel}_fresh")


def anl_water_thermal() -> tuple[float, float]:
    """(D, Sigma_a) of water in the ANL thermal group (<0.625 eV)."""
    v = reg("hrr_xs2g.anl_water_3g")
    return v[2], v[5]


# ----------------------------------------------------------------- thermal cell (A-160, A-175)
def water_sa_2200() -> float:
    o = other_n()
    return o["NH"] * xs("H-1", "sigma_g") + o["NO"] * xs("O-16", "sigma_g")


def one_over_v(e):
    """sigma(E)/sigma(2200 m/s) of a 1/v absorber."""
    return model.np.sqrt(0.0253 / e)


def uranium_thermal(nuc: str, what: str, e):
    """Capture ("g"), fission ("f") or absorption ("a") cross section of U-235
    or U-238 below 0.7 eV, barns (ENDF/B-VIII.0, 294 K, log-log table)."""
    t = model.np.array(data.nuclear()["lattice_ch09"][nuc]["thermal_table"]["value"], float)
    g, f = (model.interp_loglog(e, t[:, 0], t[:, i]) for i in (1, 2))
    return {"g": g, "f": f, "a": g + f}[what]


_SPEC: dict = {}


def spectrum(n5: float, n8: float, n_h: float, sa_1v: float, n_mesh: int | None = None):
    """Thermal spectrum of a homogeneous medium: U-235 and U-238 densities,
    hydrogen density, and the 2200 m/s absorption sa_1v (1/cm) of everything
    that follows 1/v. Returns (E, dE, phi)."""
    mesh, e_min = reg("ch09.spectrum_mesh")
    kt = data.constant("k_B_eV_per_K") * reg("ch09.fuel_temp_K")

    def sa(e):
        return (n5 * uranium_thermal("U-235", "a", e) + n8 * uranium_thermal("U-238", "a", e)
                + sa_1v * one_over_v(e))
    return model.free_gas_spectrum(kt, xs("H-1", "sigma_s_free"), n_h, sa,
                                   reg("hrr_lattice.group5_bounds_eV")[4],
                                   int(n_mesh or mesh), float(e_min))


def spectrum_averages(*medium, n_mesh: int | None = None) -> dict:
    """Flux averages below 0.625 eV in that medium: the 1/v factor and the
    cross sections of the two uranium nuclides (barns)."""
    key = tuple(round(float(x), 12) for x in medium) + (n_mesh,)
    if key not in _SPEC:
        e, de, phi = spectrum(*medium, n_mesh=n_mesh)
        av = lambda v: model.flux_average(de, phi, v)
        _SPEC[key] = {"inv_v": av(one_over_v(e)),
                      "sa5": av(uranium_thermal("U-235", "a", e)),
                      "sf5": av(uranium_thermal("U-235", "f", e)),
                      "sa8": av(uranium_thermal("U-238", "a", e))}
    return _SPEC[key]


def cell_medium(meat: dict, water_scale: float = 1.0,
                widths: list[float] | None = None) -> tuple[float, float, float, float]:
    """The half cell mixed evenly: (N5, N8, N_H, 2200 m/s 1/v absorption)."""
    w = widths if widths is not None else cell_widths()
    vw, va = extra_vf()
    on, b = other_n(), sum(w)
    water = water_scale * (w[2] + vw * w[3]) / b
    n_al = (meat["NAl"] * w[0] + on["NAl_clad"] * (w[1] + va * w[3])) / b
    return (meat["N5"] * w[0] / b, meat["N8"] * w[0] / b, on["NH"] * water,
            water_sa_2200() * water + n_al * xs("Al-27", "sigma_g"))


def thick_water(n_mesh: int | None = None) -> dict:
    """Averages in water alone, the case with a known answer (ANL 0.0190 1/cm)."""
    return spectrum_averages(0.0, 0.0, other_n()["NH"], water_sa_2200(), n_mesh=n_mesh)


def thermal_constants(meat: dict, water_scale: float = 1.0,
                      widths: list[float] | None = None) -> dict:
    """The one set of thermal constants of a cell, all from its own spectrum."""
    q = dict(spectrum_averages(*cell_medium(meat, water_scale, widths)))
    q["sa_al"] = xs("Al-27", "sigma_g") * q["inv_v"]
    q["sa_w"] = water_scale * water_sa_2200() * q["inv_v"]
    return q


def eta_anl(fuel: str, meat: dict) -> float:
    """eta of the uranium from the benchmark's printed thermal cross sections
    (a ratio inside one set; our own spectrum gives the same to 0.1 %)."""
    g3 = xs3g(fuel)[2]
    return model.eta_mix(nu235(), meat["N5"], g3[1], g3[0], meat["N8"], g3[2])


def thermal_regions(meat: dict, fuel: str = "leu", water_scale: float = 1.0,
                    widths: list[float] | None = None) -> dict:
    """One-group thermal constants of the four slab regions (meat, clad,
    water, extra): Sigma_a, Sigma_tr, Sigma_s (transport-corrected), the
    uranium part of the meat absorption, nu Sigma_f = eta x that part, and the
    hydrogen density (slowing-down source, A-161). Absorption: the spectrum of
    this cell (A-175). Transport cross section of water: ANL's thick-water value
    times the ratio of the total cross section in the two spectra (Monte Carlo
    tallies). water_scale multiplies the water atom densities."""
    if HERE not in sys.path:  # another chapter's program may have reset the path
        sys.path.append(HERE)
    from montecarlo import water_scatter_ratio
    q = thermal_constants(meat, water_scale, widths)
    ss_al = data.nuclear()["neutron_xs"]["elements"]["Al"]["sigma_s_bound"]
    ss5 = xs("U-235", "sigma_s_bound")
    ss8 = xs("U-238", "sigma_s_bound")
    on = other_n()
    str_w = water_scale * water_scatter_ratio() / (3.0 * anl_water_thermal()[0])
    mu_al = 2.0 / (3.0 * awr("Al-27"))
    mu_u = 2.0 / (3.0 * awr("U-238"))
    # meat
    sa_u = meat["N5"] * q["sa5"] + meat["N8"] * q["sa8"]
    sa_m = sa_u + meat["NAl"] * q["sa_al"]
    ss_m = meat["NAl"] * ss_al * (1 - mu_al) + (meat["N5"] * ss5 + meat["N8"] * ss8) * (1 - mu_u)
    # clad
    sa_c = on["NAl_clad"] * q["sa_al"]
    ss_c = on["NAl_clad"] * ss_al * (1 - mu_al)
    # water: scattering = transport - absorption
    sa_w = q["sa_w"]
    ss_w = str_w - sa_w
    # extra: volume mix
    vw, va = extra_vf()
    sa_x = vw * sa_w + va * sa_c
    ss_x = vw * ss_w + va * ss_c
    nh = on["NH"] * water_scale
    return {
        "widths": widths if widths is not None else cell_widths(),
        "sa": [sa_m, sa_c, sa_w, sa_x],
        "ss": [ss_m, ss_c, ss_w, ss_x],
        "st": [sa_m + ss_m, sa_c + ss_c, sa_w + ss_w, sa_x + ss_x],
        "sa_u": sa_u,
        "nusf": eta_anl(fuel, meat) * sa_u,
        "q": [0.0, 0.0, nh, vw * nh],
        "const": q,
    }


def thermal_cp(meat: dict, fuel: str = "leu", water_scale: float = 1.0,
               widths: list[float] | None = None) -> dict:
    """Thermal CP solution of the half cell; region-average fluxes, f, zeta."""
    tr = thermal_regions(meat, fuel, water_scale, widths)
    n_sub = reg("ch09.cp_subregions")
    xs_, phi, rg, wsub, _ = model.slab_cp_flux(tr["widths"], tr["st"], tr["ss"], tr["q"],
                                               n_sub, reg("ch09.cp_periods"))
    avg = [model.region_average(phi, rg, wsub, r) for r in range(4)]
    w = tr["widths"]
    absr = [tr["sa"][r] * avg[r] * w[r] for r in range(4)]
    f = tr["sa_u"] * avg[0] * w[0] / sum(absr)
    return {"x": xs_, "phi": phi, "reg": rg, "wsub": wsub, "avg": avg, "f": f,
            "regions": tr, "abs": absr}


# ----------------------------------------------------------------- resonance part
def xi_sigma_v(meat: dict, water_scale: float = 1.0,
               widths: list[float] | None = None) -> float:
    """sum over the half cell of xi Sigma_p V (per unit area), resonance range."""
    w = widths if widths is not None else cell_widths()
    on = other_n()
    sh, so, sal, su = h_elastic_epi(), o_elastic_epi(), al_sigma_s_epi(), sigma_pot_u()
    xh, xo, xal, xu = (model.xi(awr(n)) for n in ("H-1", "O-16", "Al-27", "U-238"))
    water = water_scale * (on["NH"] * sh * xh + on["NO"] * so * xo)
    clad = on["NAl_clad"] * sal * xal
    m = meat["NAl"] * sal * xal + (meat["N5"] + meat["N8"]) * su * xu
    vw, va = extra_vf()
    return m * w[0] + clad * w[1] + water * w[2] + (vw * water + va * clad) * w[3]


def sigma_p_regions(meat: dict, water_scale: float = 1.0) -> dict:
    """Potential (epithermal) macroscopic scattering of each region, 1/cm."""
    on = other_n()
    sh, so, sal, su = h_elastic_epi(), o_elastic_epi(), al_sigma_s_epi(), sigma_pot_u()
    water = water_scale * (on["NH"] * sh + on["NO"] * so)
    clad = on["NAl_clad"] * sal
    vw, va = extra_vf()
    return {"meat_other": meat["NAl"] * sal + meat["N5"] * su,
            "clad": clad, "water": water, "extra": vw * water + va * clad}


def tau_moderator(meat: dict, water_scale: float = 1.0, with_extra: bool = True,
                  widths: list[float] | None = None) -> float:
    """Optical thickness (potential scattering) between two meat slabs."""
    w = widths if widths is not None else cell_widths()
    s = sigma_p_regions(meat, water_scale)
    t = s["clad"] * w[1] + s["water"] * w[2] + (s["extra"] * w[3] if with_extra else 0.0)
    return 2.0 * t


def i_eff_exact(meat: dict, t_k: float, water_scale: float = 1.0,
                widths: list[float] | None = None, e_cut: float = 0.625) -> float:
    """U-238 effective resonance integral in the HRR slab lattice (exact
    slab NR), resonances E < 1 keV plus the 1/v tail above e_cut."""
    g = reg("ch09.res_grid")
    tab = u238_table(t_k)
    s = sigma_p_regions(meat, water_scale)
    w = widths if widths is not None else cell_widths()
    ires = model.i_res_slab_exact(tab, meat["N8"], s["meat_other"], sigma_pot_u(),
                                  2.0 * w[0], tau_moderator(meat, water_scale, True, w),
                                  int(g[0]), float(g[1]))
    return ires + model.i_one_over_v(xs("U-238", "sigma_g"), e_cut)


def sigma_b_equivalence(meat: dict, dancoff: float, bell: float = 1.0) -> float:
    """Background cross section per U-238 atom (equivalence theory)."""
    t = 2.0 * cell_widths()[0]
    se = model.sigma_escape(2.0 * t, dancoff, bell)
    s = sigma_p_regions(meat)
    return (s["meat_other"] + se) / meat["N8"]


def p_resonance(meat: dict, i_eff: float, water_scale: float = 1.0,
                widths: list[float] | None = None) -> float:
    w = widths if widths is not None else cell_widths()
    return model.resonance_escape(meat["N8"] * w[0], i_eff, xi_sigma_v(meat, water_scale, w))


# ----------------------------------------------------------------- fast fission (A-170)
def epsilon_estimate(fuel: str, meat: dict, flux_key: str) -> float:
    """1 + nu8 F8 / (nu5 F5,th) with ANL 3-group sigma and the ANL core
    flux ratio phi_1/phi_th (A-170)."""
    fl = reg(flux_key)
    g = xs3g(fuel)
    f8 = meat["N8"] * g[0][3] * fl[0]
    f5 = meat["N5"] * g[2][1] * fl[3]
    return 1.0 + nu238_fast() * f8 / (nu235() * f5)


# ----------------------------------------------------------------- epithermal U-235 (A-176)
def i_u235(fuel: str = "leu") -> tuple[float, float]:
    """Effective epithermal absorption integral of U-235 (b) and the fission
    share of it: the benchmark's printed ratio sigma_a5/sigma_a8 of group 2
    times our own U-238 integral of the nominal cell; constant in every scan."""
    g = xs3g(fuel)[1]
    if fuel not in _I8:
        _I8[fuel] = i_eff_exact(meat_anl(fuel), reg("ch09.fuel_temp_K"))
    return _I8[fuel] * g[0] / g[2], g[1] / g[0]


_I8: dict = {}


def with_u235(d: dict, meat: dict, water_scale: float = 1.0,
              widths: list[float] | None = None, fuel: str = "leu") -> float:
    """k_inf when epithermal neutrons are absorbed in U-238 AND in U-235: both
    integrals share one slowing-down exponent; the U-235 share of what is lost
    gives nu x (fission share) new neutrons."""
    w = widths if widths is not None else cell_widths()
    i5, fis = i_u235(fuel)
    n8i, n5i = meat["N8"] * d["I"], meat["N5"] * i5
    p = model.resonance_escape((n8i + n5i) * w[0], 1.0, xi_sigma_v(meat, water_scale, w))
    return d["eps"] * (p * d["eta"] * d["f"] + (1.0 - p) * n5i / (n5i + n8i) * nu235() * fis)


# ----------------------------------------------------------------- four factors
FLUX_KEY = {"heu": "hrr_lattice.flux_heu_bol", "meu": "hrr_lattice.flux_meu_bol",
            "leu": "hrr_anl.flux_leu_bol"}


def four_factor(fuel: str, meat: dict | None = None, t_k: float | None = None,
                water_scale: float = 1.0, widths: list[float] | None = None,
                bell: float | None = None, xs_fuel: str | None = None) -> dict:
    """eta, f, p, epsilon and k_inf of the plate cell. eta from the ANL
    thermal group of `xs_fuel` (default: `fuel`); f from the cell's own spectrum; p from the exact slab NR integral, or from equivalence theory with the
    given Bell factor."""
    meat = meat or meat_anl(fuel)
    t_k = t_k or reg("ch09.fuel_temp_K")
    xf = xs_fuel or fuel
    eta = eta_anl(xf, meat)
    cp = thermal_cp(meat, xf, water_scale, widths)
    if bell is None:
        i_eff = i_eff_exact(meat, t_k, water_scale, widths)
    else:
        w = widths if widths is not None else cell_widths()
        c = model.dancoff_slab(tau_moderator(meat, water_scale, True, w))
        se = model.sigma_escape(2.0 * 2.0 * w[0], c, bell)
        sb = (sigma_p_regions(meat, water_scale)["meat_other"] + se) / meat["N8"]
        g = reg("ch09.res_grid")
        i_eff = (model.i_res_homogeneous(u238_table(t_k), sb, sigma_pot_u(), int(g[0]), g[1])
                 + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625))
    p = p_resonance(meat, i_eff, water_scale, widths)
    eps = epsilon_estimate(xf, meat, FLUX_KEY[xf])
    return {"eta": eta, "f": cp["f"], "p": p, "eps": eps, "I": i_eff,
            "k": model.k_four(eta, cp["f"], p, eps), "cp": cp}


def uranium_density_of(meat: dict) -> float:
    return model.uranium_density(meat["N5"], meat["N8"], mass("U-235"), mass("U-238"))


_BELL = {}


def bell_fit(fuel: str = "leu") -> float:
    """Bell factor that makes equivalence theory reproduce the exact slab
    integral of the nominal cell (fitted once, cached)."""
    if fuel not in _BELL:
        from scipy.optimize import brentq
        meat = meat_anl(fuel)
        t_k = reg("ch09.fuel_temp_K")
        target = i_eff_exact(meat, t_k)
        g = reg("ch09.res_grid")
        tab = u238_table(t_k)
        c = model.dancoff_slab(tau_moderator(meat))

        def f(a):
            sb = sigma_b_equivalence(meat, c, a)
            return (model.i_res_homogeneous(tab, sb, sigma_pot_u(), int(g[0]), g[1])
                    + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625) - target)
        _BELL[fuel] = brentq(f, 0.5, 3.0)
    return _BELL[fuel]


def leakage(s: float = 1.0) -> dict:
    """Non-leakage probabilities of the bare-equivalent core (ANL buckling)
    with the EIR two-group cell constants, tau and L2 scaled with the
    hydrogen-density ratio s (A-171)."""
    g = reg("hrr_xs2g.fuel_leu_bu0")
    b2 = reg("hrr.anl_buckling_cm2")
    d = model.k_two_group_bare(g, b2)
    tau, l2 = d["tau"] / s ** 2, d["L2"] / s
    return {"tau": tau, "L2": l2, "P_FNL": 1.0 / (1.0 + tau * b2),
            "P_TNL": 1.0 / (1.0 + l2 * b2), "B2": b2, "two_group": d}


def h_ratio(widths: list[float], water_scale: float = 1.0) -> float:
    """Hydrogen per unit cell volume relative to the benchmark cell."""
    vw, _ = extra_vf()
    w0 = cell_widths()
    h = lambda w: (w[2] + vw * w[3]) / sum(w)
    return water_scale * h(widths) / h(w0)
