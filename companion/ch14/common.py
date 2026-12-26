"""Chapter 14 shared inputs: every register and nuclear-data key in one place."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch14/model.py)

ND = data.nuclear()
XS = ND["neutron_xs"]["nuclides"]
FY = ND["fission_yields"]
NA = data.constant("NA_per_mol")
M235 = 235.0439299        # g/mol, AME2020 atomic mass (rounded); see molar()
M238 = 238.0507884


def molar(nuc: str) -> float:
    """Atomic mass in g/mol from the AME2020 mass excess (u = 931.494 MeV)."""
    a = int(nuc.split("-")[1].rstrip("m"))
    return a + data.mass_excess(nuc) / data.constant("u_c2_MeV")


def xs(nuc: str, key: str, alt: str | None = None) -> float:
    e = XS[nuc][key]
    return float(e[alt]) if alt else float(e["value"])


# ------------------------------------------------------------ benchmark data
def anl_flux(state: str = "bol") -> list[float]:
    """ANL 20 % core-average three-group fluxes [fast, epithermal, thermal]."""
    f = data.reg(f"hrr_anl.flux_leu_{state}")
    return [f[0], f[1], f[3]]


def anl_xs3() -> list[list[float]]:
    """ANL EPRI-CELL fresh LEU cell: per group [sa235, sf235, sa238, sf238] b."""
    return data.reg("hrr_lattice.xs3g_leu")


def group_bounds_ev() -> list[float]:
    """Three-group bounds [5.53 keV, 0.625 eV] from ANL's five-group set."""
    b = data.reg("hrr_lattice.group5_bounds_eV")
    return [b[2], b[4]]


def ref_thermal() -> tuple[float, float, float]:
    """(ANL thermal-group U-235 fission, 2200 m/s sigma_f, g_f) for A-260."""
    return anl_xs3()[2][1], xs("U-235", "sigma_f"), xs("U-235", "g_f")


def sigma_thermal(nuc: str, kind: str = "g") -> float:
    """Thermal-group cross section (b) of nuc by the Westcott ratio rule."""
    r3, r0, rg = ref_thermal()
    s0 = xs(nuc, f"sigma_{kind}")
    g = xs(nuc, f"g_{kind}")
    return model.thermal_group_sigma(s0, g, r3, r0, rg)


def sigma_epi(nuc: str, kind: str = "g") -> float:
    hi, lo = group_bounds_ev()
    key = f"I_{kind}"
    return model.epithermal_group_sigma(xs(nuc, key), lo, hi) if key in XS[nuc] else 0.0


def chain_data() -> "model.ChainData":
    """Three-group microscopic data of the heavy-metal chain (A-260)."""
    x = anl_xs3()
    sa = {"U-235": [x[g][0] for g in range(3)], "U-238": [x[g][2] for g in range(3)]}
    sf = {"U-235": [x[g][1] for g in range(3)], "U-238": [x[g][3] for g in range(3)]}
    for n in ("U-236", "Pu-239", "Pu-240", "Pu-241"):
        cap = [0.0, sigma_epi(n, "g"), sigma_thermal(n, "g")]
        fis = [0.0, 0.0, 0.0]
        if "sigma_f" in XS[n]:
            fis = [0.0, sigma_epi(n, "f"), sigma_thermal(n, "f")]
        sa[n] = [c + f for c, f in zip(cap, fis)]
        sf[n] = fis
    lam = {n: model.lam(data.half_life(n, "s")) for n in ("U-239", "Np-239", "Pu-241")}
    return model.ChainData(sa=sa, sf=sf, lam=lam)


# ------------------------------------------------------------ fuel element
def u235_per_standard() -> float:
    return float(data.reg("hrr.u235_per_standard"))


def control_fraction() -> float:
    return data.reg("hrr_cycle14.u235_control_plates") / data.reg("hrr.plates_standard")


def u238_per_standard() -> float:
    w = data.reg("hrr.enrichment") / 100.0
    return u235_per_standard() * (1.0 - w) / w


def equivalent_elements() -> float:
    """Standard-element equivalents in the core: 21 + 4 x 17/23."""
    return data.reg("hrr.n_standard") + data.reg("hrr.n_control") * control_fraction()


def element_n0() -> "list[float]":
    """Atoms per fresh standard element, CHAIN order."""
    n = [0.0] * len(model.CHAIN)
    n[0] = u235_per_standard() / molar("U-235") * NA
    n[2] = u238_per_standard() / molar("U-238") * NA
    return n


def fiss_per_joule() -> float:
    return float(data.reg("hrr.fissions_per_joule"))


def power_w() -> float:
    return data.reg("hrr.power") * 1.0e6


def element_fission_rate() -> float:
    """Fissions/s in the average standard element at full power (A-261)."""
    return power_w() * fiss_per_joule() / equivalent_elements()


def bol_core() -> list[tuple[float, float]]:
    """(burnup %, U-235 weight in standard-element units) of every element of
    the benchmark BOL core: 21 standard and 4 control elements."""
    out = []
    for b, n in data.reg("hrr_cycle14.bol_burnup_counts"):
        out += [(float(b), 1.0)] * int(n)
    out += [(float(data.reg("ch11.cfe_burnup_pct")), control_fraction())] * data.reg("hrr.n_control")
    return out


def kinf_table() -> tuple[list[float], list[float]]:
    """ANL EPRI-CELL k_inf of the LEU cell vs burnup (with Xe, Sm, FP)."""
    rows = data.reg("hrr_lattice.kinf_burnup")
    return [r[0] for r in rows], [r[3] for r in rows]


def kinf_of_b(b: float) -> float:
    xs_, ks = kinf_table()
    return model.interp(b, xs_, ks)


# ------------------------------------------------------------ poisons
def fy(parent: str, product: str, kind: str = "cum", lib: str = "endf") -> float:
    e = FY[parent][product]
    return float(e[kind] if lib == "endf" else e[f"jeff311_{kind}"])


def xe_yields(parent: str = "U-235", lib: str = "endf") -> tuple[float, float]:
    """(gamma_I, gamma_X): cumulative I-135 and the part of the cumulative
    Xe-135 yield that does not pass through I-135 (direct Xe-135 and
    Xe-135m, which decays to it in minutes)."""
    gi = fy(parent, "I-135", "cum", lib)
    gt = fy(parent, "Xe-135", "cum", lib)
    return gi, gt - gi


def sm_yields(parent: str = "U-235", lib: str = "endf") -> tuple[float, float]:
    """(gamma_Pm, gamma_Sm): cumulative Pm-149 (Nd-149 decays in 1.7 h) and
    the direct Sm-149 yield."""
    return fy(parent, "Pm-149", "cum", lib), fy(parent, "Sm-149", "ind", lib)


def xenon(parent: str = "U-235", lib: str = "endf") -> "model.Poison":
    gi, gx = xe_yields(parent, lib)
    return model.Poison(gp=gi, gx=gx,
                        lp=model.lam(data.half_life("I-135", "s")),
                        lx=model.lam(data.half_life("Xe-135", "s")),
                        sx=sigma_thermal("Xe-135") * model.BARN,
                        sp=sigma_thermal("I-135") * model.BARN)


def samarium(parent: str = "U-235", lib: str = "endf") -> "model.Poison":
    gp, gs = sm_yields(parent, lib)
    return model.Poison(gp=gp, gx=gs,
                        lp=model.lam(data.half_life("Pm-149", "s")), lx=0.0,
                        sx=sigma_thermal("Sm-149") * model.BARN,
                        sp=sigma_thermal("Pm-149") * model.BARN)


def nu_u235() -> float:
    return float(ND["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])


def nu_pu239() -> float:
    return float(ND["lattice_ch09"]["Pu-239"]["nu_bar_thermal"]["value"])


def core_fission_density_bol() -> float:
    """Not needed for worth (ratios only); kept for the X/I densities."""
    return 1.0


# ------------------------------------------------------------ v4 additions
def anl_xs3_full() -> list[list[float]]:
    return anl_xs3()


def eir_row(key: str = "fuel_leu_bu0") -> list[float]:
    """EIR two-group cell row [D1, D2, Sa1, Sa2, nuSf1, nuSf2, S12, kinf]."""
    return [float(v) for v in data.reg(f"hrr_xs2g.{key}")]


def anl_keff(state: str) -> float:
    return float(data.reg(f"hrr_anl.keff_leu_{state}"))


def anl_balance_eol() -> dict:
    """ANL LEU EOL neutron balance: absorptions (per absorbed-plus-leaked
    neutron) by row name, and fissions by nuclide."""
    rows = [r.strip() for r in data.reg("hrr_lattice.inventory_rows").split(",")]
    ab = data.reg("hrr_lattice.inventory_leu_eol_abs")
    fi = data.reg("hrr_lattice.inventory_leu_eol_fis")
    fis_names = ["U-235", "U-236", "U-238", "Pu-239", "Pu-240", "Pu-241", "Pu-242"]
    return {"abs": dict(zip(rows, ab)), "fis": dict(zip(fis_names, fi))}


def m235_core() -> float:
    """U-235 mass of the whole core (g): 21 standard + 4 x 17/23."""
    return u235_per_standard() * equivalent_elements()


def u_per_standard() -> float:
    """Uranium mass of one standard element (g) from 390 g and 20 wt%."""
    return u235_per_standard() / (data.reg("hrr.enrichment") / 100.0)


def handover() -> dict:
    """Chapter 10's trap-flux hand-over (flat dict, names source.state.kind.
    where.axial); Chapter 10 owns these numbers."""
    h = load(10, "handover")
    return h.load()


def reg14(key: str):
    return data.reg(f"ch14.{key}")


def nu_of(nuc: str) -> float:
    if nuc == "U-235":
        return nu_u235()
    return float(ND["lattice_ch09"][nuc]["nu_bar_thermal"]["value"])
