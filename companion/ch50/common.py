r"""Chapter 50 shared inputs.  Teaching values come from the register group ch50
(ledger A-980 ... A-993; the tag and the opened source stand beside every value).
Quantities other chapters own are READ BY NAME and never restated:

  hrr.*                    power, coolant flow, active height, plate counts (tag b)
  hrr_anl.flux_leu_bol     core group fluxes (tag b); the thermal group is index 3
  neutron_xs               2200 m/s capture cross sections, resonance integrals (Ch 6)
  materials24.*            griess, griess_facts, al6061 rows (Chapter 24, tag b)
  materials06.density_Al   aluminium density (tag b)
  ch22.pool                the teaching pool: 200 m3, 24 m2, 10 m (A-421, tag c)
  ch20 hand-over           core channel velocity
  waste.resin              Chapter 55's ion-exchange bed (A-1085, tag c), read live
  Chapter 48 code          evap_power(): the evaporation of the same pool surface

No water-chemistry specification, limit, set point or changeout criterion appears
anywhere in this chapter."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-24"


def r(key: str):
    return data.entry(f"ch50.{key}")["value"]


# ---------------------------------------------------------------- constants
_K = data.nuclear()["constants"]
NA = float(_K["NA_per_mol"]["value"])
E_C = float(_K["e_C"]["value"])
KB_EV = float(_K["k_B_eV_per_K"]["value"])
F = NA * E_C                       # Faraday constant, C/mol
R_GAS = KB_EV * E_C * NA           # J/(mol K)
EV_J = E_C                         # 1 eV in J


def _aw(sym):
    return float(data.nuclear()["atomic_weight"][sym]["value"])


M_AL, M_O, M_H, M_C = _aw("Al"), _aw("O"), _aw("H"), _aw("C")
M_CO, M_MN, M_ZN = _aw("Co"), _aw("Mn"), _aw("Zn")

# ------------------------------------------------------------- register groups
WI = r("water_ion")
IC = r("ion_cond")
KWI = r("kw_iapws")
DIFF = r("diffusion")
CO2EQ = r("co2_air")
P_CO2 = float(r("co2_partial"))
SPEC = r("al_species")
AL_LEVEL = float(r("al_level"))
PIT = r("pit")
COR = r("corrosion")
RES = r("resin_eq")
MTZ = r("mtz")
KL = r("co2_transfer")
LAKE = r("co2_lake")
MK = r("makeup")
FIL = r("filter")
ACT = r("activation")
HYD = r("hydrogen")
RDOSE = r("resin_dose")
X_D = float(r("deuterium"))
POOL_FLUX = float(r("pool_flux"))
PUZ = r("puzzle")
SITES = r("resin_sites")
CONTACT = r("contact")
HANG = r("hanger")


# ------------------------------------------------------------ the pool (two geometries)
POOL = data.reg("ch22.pool")                     # A-421, tag c: 200 m3, 24 m2, 10 m
V_REG = float(POOL["volume_m3"])                 # the register's volume
A_SURF = float(POOL["surface_m2"])
DEPTH = float(POOL["depth_m"])
V_GEOM = A_SURF * DEPTH                          # 24 x 10 = 240 m3 (U-473 of Chapter 48)
VOLUMES = (("register", V_REG), ("geometry", V_GEOM))

# --------------------------------------------------------------- benchmark values
P_NOM = float(data.reg("hrr.power")) * 1e6
Q_LOOP_M3_H = float(data.reg("hrr.coolant_flow"))
Q_LOOP = Q_LOOP_M3_H / 3600.0
T_IN = float(data.reg("hrr.inlet_temperature"))
H_ACTIVE_M = float(data.reg("hrr.active_height")) / 1000.0
N_STD, N_CTL = int(data.reg("hrr.n_standard")), int(data.reg("hrr.n_control"))
PL_STD, PL_CTL = int(data.reg("hrr.plates_standard")), int(data.reg("hrr.plates_control"))
N_PLATES = N_STD * PL_STD + N_CTL * PL_CTL
MEAT_W_M = float(str(data.reg("hrr.meat")).split("x")[1]) / 1000.0     # "0.51 x 63 x 600"
CLAD_MM = float(data.reg("hrr.clad_thickness"))
PHI_TH = float(data.entry("hrr_anl.flux_leu_bol")["value"][3])          # core thermal group
PHI_EPI = float(data.entry("hrr_anl.flux_leu_bol")["value"][1])         # 0.625 eV - 5.531 keV
E_LO_EV, E_HI_EV = 0.625, 5531.0


def _json(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
        return json.load(fh)


H20 = _json("companion/ch20/expected/handover.json")
V_CHANNEL = float(H20["v_channel_m_s"])
H48 = _json("companion/ch48/expected/handover.json")
_h48 = H48["balance.loop_mass_flow"]
assert _h48["tag"] == "m"

# --------------------------------------------------------------- Chapter 24 rows
GRIESS = data.entry("materials24.griess")
GRIESS_FACTS = data.entry("materials24.griess_facts")
RHO_AL = float(data.entry("materials06.density_Al")["value"])

# ------------------------------------------------------------ Chapter 55 resin bed
W55 = data.entry("waste.resin")
RESIN55 = W55["value"]


def xs(nuc: str, key: str = "sigma_g") -> float:
    """Neutron data of Chapter 6: 2200 m/s capture or resonance integral, in cm2 / b."""
    v = float(data.nuclear()["neutron_xs"]["nuclides"][nuc][key]["value"])
    return v * 1e-24 if key == "sigma_g" else v


def xs_b(nuc: str, key: str = "sigma_g") -> float:
    return float(data.nuclear()["neutron_xs"]["nuclides"][nuc][key]["value"])


# ------------------------------------------------------------ Chapter 48 evaporation
c48 = load(48, "common")


def visc(T_C: float) -> float:
    """Viscosity of water, Pa s, from the book's water table (Chapter 48 reader)."""
    return float(c48.water(T_C, "mu"))


def diff_m2_s(ion: str, T_C: float = 25.0) -> float:
    """Diffusion coefficient at T_C (PHREEQC form: exponential times viscosity ratio)."""
    D, a, _z = DIFF[ion]
    T = T_C + 273.15
    return D * math.exp(a / T - a / 298.15) * visc(25.0) / visc(T_C)


def lam_ion(ion: str, T_C: float = 25.0) -> float:
    """Conductivity per equivalent, S cm2/eq: |z| F2 D / (R T) (Nernst-Einstein)."""
    z = DIFF[ion][2]
    return z * F * F * diff_m2_s(ion, T_C) / (R_GAS * (T_C + 273.15)) * 1.0e4


def lam_table(T_C: float = 25.0) -> dict:
    return {k: lam_ion(k, T_C) for k in ("H", "OH", "Na", "Cl", "HCO3", "SO4")}


LAM = lam_table(25.0)
T_POOL = 38.0


def pkw(T_C: float) -> float:
    """pKw from IAPWS R11-24 at the density of the book's water table."""
    return m.pkw_iapws(T_C + 273.15, float(c48.water(T_C, "rho")) / 1000.0, KWI)


assert abs(m.pkw_iapws(KWI["test_T_K"], KWI["test_rho"], KWI) - KWI["test_pKw"]) < 2e-6


def co2_const(T_C: float):
    """(K_H mol/(L atm), Ka1) at T_C from the analytic PHREEQC forms."""
    T = T_C + 273.15
    kh = 10.0 ** m.logk_analytic(CO2EQ["logKH"], T)
    ka = 10.0 ** (m.logk_analytic(CO2EQ["logK_CO3_HCO3"], T) - m.logk_analytic(CO2EQ["logK_CO3_CO2"], T))
    return kh, ka


def co2_water(T_C: float, p_atm: float | None = None):
    """Pure water at T_C open to air: (CO2 mol/L, H+, pH, HCO3-, OH-)."""
    kh, ka = co2_const(T_C)
    kw = 10.0 ** (-pkw(T_C))
    co2, h, pH, hco3 = m.co2_pool(kh, P_CO2 if p_atm is None else p_atm, ka, kw)
    return co2, h, pH, hco3, kw / h


def kL_lake(T_C: float) -> float:
    """Transfer velocity of CO2 at a windless lake surface, m/s: k600 (600/Sc)^(1/2)."""
    nu = visc(T_C) / float(c48.water(T_C, "rho"))
    Sc = nu / diff_m2_s("CO2", T_C)
    return LAKE["k600_cm_h"] / 100.0 / 3600.0 * math.sqrt(600.0 / Sc)


def evaporation_m3_d(T_C: float = 38.0) -> float:
    """Evaporated volume of the SAME 24 m2 surface, from Chapter 48's own function."""
    q, _ = c48.evap_power(T_C)
    return q * 86400.0 / 1000.0


def west(T_C: float = T_POOL) -> float:
    """Group thermal flux (n times mean speed) to 2200 m/s rate: sqrt(pi)/2 sqrt(293.6/T)."""
    return math.sqrt(math.pi) / 2.0 * math.sqrt(293.6 / (T_C + 273.15))


PHI_E_LETH = PHI_EPI / math.log(E_HI_EV / E_LO_EV)


def capture_cm2(nuc: str) -> float:
    """Effective capture cross section for the core THERMAL GROUP flux: thermal part with the
    Maxwell factor plus the 1/E part above 0.625 eV (resonance integral, no shielding)."""
    return (xs_b(nuc) * west() + xs_b(nuc, "I_g") * PHI_E_LETH / PHI_TH) * 1e-24


def lam_of(nuc: str) -> float:
    return math.log(2.0) / data.half_life(nuc)


def out(name: str) -> str:
    return os.path.join(ROOT, "companion", "ch50", "expected", name + ".txt")


def plate_area_m2() -> float:
    """Wetted area of the fuel plates counted by their MEAT strip only (both faces):
    a LOWER bound on the true clad area."""
    return N_PLATES * 2.0 * MEAT_W_M * H_ACTIVE_M


def corrosion_budget(j_uA_cm2: float | None = None) -> dict:
    """Uniform corrosion of the plates at current density j (A-985): current,
    equivalents per day, moles and mass of aluminium per day, penetration."""
    j = COR["j_uniform_uA_cm2"] if j_uA_cm2 is None else j_uA_cm2
    A = plate_area_m2()
    I = j * 1e-6 * A * 1e4
    eq_d = m.eq_rate_per_s(I, F) * 86400.0
    mol_d = eq_d / 3.0
    pen = m.penetration_cm_per_s(j * 1e-6, M_AL, 3, RHO_AL, F) * 365.25 * 86400.0 * 1e4
    return dict(j=j, A=A, I=I, eq_d=eq_d, mol_d=mol_d, mass_d=mol_d * M_AL, pen_um_yr=pen)


# Loading Chapter 48's module leaves the sibling chapters' folders at the FRONT of
# sys.path, and a later `import l_e` would then find Chapter 48's file. Put this
# chapter's folder first and drop the other chapter folders.
_COMP = os.path.dirname(HERE)
sys.path[:] = [HERE] + [p for p in sys.path
                        if p != HERE and not (os.path.dirname(p) == _COMP and os.path.basename(p).startswith("ch"))]
