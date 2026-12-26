"""Chapter 46 shared inputs.  Teaching values come from the register group
ch46 (ledger A-1520 ... A-1531); photon coefficients are read by NAME from
Chapter 33's hand-over (narrow-beam, WITHOUT coherent scattering, the
convention its buildup tables were built with, D-943) and from the NIST
overlay of Chapter 34 (mu_en/rho); the Chapter 33 Medium class supplies the
mixtures.  No allowable stress, temperature limit or adequacy criterion."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.report import Report, ROOT, write_csv  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-24"


def r(key: str):
    return data.entry(f"ch46.{key}")["value"]


POOL = r("pool")
MECH = r("concrete_mech")
THERM = r("concrete_thermal")
LINER = r("liner")
TEMPS = r("pool_thermal")
SEIS = r("seismic")
GAM = r("gamma_face")
HYD = r("hydration")
REIN = r("reinforcement")
LEAK = r("leakage")
HDC = r("high_density")
LIFE = r("radiation_life")
DOSE_SCALE = float(r("dose_scale"))          # Gy, tag b
POUR = r("vault_pour")
RESTR = r("restraint")
YOUNG = r("young_concrete")
BLOCK = r("measured_block")
PRIMER = r("primer")
with open(os.path.join(os.path.dirname(HERE), "ch34", "expected", "handover.json"), encoding="utf-8") as _fh:
    T_VAULT = json.load(_fh)["vault.wall_concrete.zone_a"]["value"] / 100.0   # m, Chapter 34

E_PA = MECH["E_GPa"] * 1e9
NU = MECH["nu"]
ALPHA = MECH["alpha_per_K"]
FCT = MECH["f_ct_MPa"] * 1e6
RHO_C = MECH["rho_kg_m3"]
CP = THERM["cp_J_kgK"]
K_C = THERM["k_W_mK"]


def _ch33():
    p = os.path.join(os.path.dirname(HERE), "ch33", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


H33 = _ch33()

# Every Chapter 33 key this chapter reads, as LITERAL names (the gate
# check_handover.py resolves literals, not f-strings).  All are narrow-beam mu
# WITHOUT coherent scattering (the convention of Chapter 33's buildup tables,
# D-943) and its air-kerma buildup factors, always read from the SAME producer.
READS_CH33 = (
    "attenuation.concrete.0p511MeV.mu_per_cm_no_coherent",
    "attenuation.concrete.1MeV.mu_per_cm_no_coherent",
    "attenuation.concrete.2MeV.mu_per_cm_no_coherent",
    "attenuation.iron.1MeV.mu_per_cm_no_coherent",
    "buildup.concrete.1MeV.at_1mfp", "buildup.concrete.1MeV.at_2mfp",
    "buildup.concrete.1MeV.at_4mfp", "buildup.concrete.1MeV.at_7mfp",
    "buildup.concrete.1MeV.at_10mfp",
    "buildup.iron.1MeV.at_1mfp", "buildup.iron.1MeV.at_2mfp",
    "buildup.iron.1MeV.at_4mfp", "buildup.iron.1MeV.at_7mfp",
    "buildup.iron.1MeV.at_10mfp",
)
for _k in READS_CH33:
    assert _k in H33, _k


def ch33(key: str) -> float:
    return float(H33[key]["value"])


def mu33(mat: str, tag: str) -> float:
    """Narrow-beam mu (1/cm), WITHOUT coherent scattering, Chapter 33 key."""
    return ch33(f"attenuation.{mat}.{tag}.mu_per_cm_no_coherent")


def buildup_table(mat: str, tag: str):
    """(mfp, B) points of Chapter 33's air-kerma buildup table, read by name."""
    pts = [(n, ch33(f"buildup.{mat}.{tag}.at_{n}mfp")) for n in (1, 2, 4, 7, 10)]
    return np.array([p[0] for p in pts], float), np.array([p[1] for p in pts], float)


def buildup_at(mat: str, tag: str, mfp: float) -> float:
    """Log-log interpolation of B between Chapter 33's tabulated mfp points
    (flat extrapolation is NOT used: outside 1..10 mfp it raises)."""
    x, b = buildup_table(mat, tag)
    if not (x[0] <= mfp <= x[-1]):
        raise ValueError(f"{mfp} mfp outside the Chapter 33 table {x[0]}..{x[-1]}")
    return float(np.exp(np.interp(np.log(mfp), np.log(x), np.log(b))))


# ---------------------------------------------------------------- Chapter 24
# The fast-fluence comparison scale and the pool-wall fast field are Chapter
# 24's (merged): read BY NAME, with their energy basis (E > 0.1 MeV).
import re  # noqa: E402

_F24 = data.entry("materials24.concrete_field")
FLUENCE_SCALE_CM2 = float(_F24["value"]["fluence_n_cm2"])   # n/cm2, E > 0.1 MeV
FLUENCE_SCALE_TAG = _F24["tag"]                              # "b"
STRENGTH_FRACTION24 = float(_F24["value"]["strength_lower_bound_fraction"])
TENSILE_LOSS24 = float(_F24["value"]["tensile_loss_up_to"])
DECADE_CM24 = tuple(data.entry("materials24.concrete_attenuation")["value"])
YEARS24 = float(data.entry("ch24.concrete_years")["value"])
FAST_BASIS = "E > 0.1 MeV"


def _ch24_line(label: str) -> float:
    """A number printed by Chapter 24's lesson i-concrete (expected/l_concrete.txt),
    found by its printed label."""
    p = os.path.join(os.path.dirname(HERE), "ch24", "expected", "l_concrete.txt")
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(label):
                mt = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line)
                return float(mt.group(1))
    raise KeyError(label)


PHI_EDGE24 = _ch24_line("phi(E > 0.1 MeV) at the core edge")       # n/(cm2 s)
RELAX_CM24 = _ch24_line("relaxation length 1/Sigma_R")             # cm of water
SEC_AT_POWER24 = _ch24_line("seconds at power in 40 years")        # s
