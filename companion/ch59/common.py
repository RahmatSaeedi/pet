r"""Chapter 59 shared inputs.

Routes, each named where used:
  Route A  hand-over keys of OTHER chapters read by name (ho): Chapter 28 (beam), 29 (target), 32 (neutron
           rate, vault thermal flux, Ar-41 rate, air-kerma constants), 33 (mu and buildup of concrete, BOTH from
           Chapter 33 so the pair cannot drift), 34 (not read as keys: its model and register are called).
  Route B  register rows of other chapters read by name (data.reg): ch34.cyclotron_source, ch34.maze_door,
           ch34.self_shielded, ch32.vault, ch32.cyclotron_beam, target29.liquid_chamber.
  Route C  evaluated nuclear data of the book (nuclides, mass excess, atomic weights, o16_np, neutron_xs).
Chapter 59's own teaching values are the register group cyc59 (A-1160 ... A-1174, tag c).
Raw strings only."""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-24"
_H: dict = {}
_Base = Report


class Report(_Base):                                   # long lines are folded instead of refused
    def line(self, text=""):
        for part in (textwrap.wrap(str(text), 78, subsequent_indent="    ", break_on_hyphens=False)
                     if len(str(text)) > 78 else [text]):
            super().line(part)


def ho(chapter: int, key: str) -> float:
    if chapter not in _H:
        p = os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected", "handover.json")
        with open(p, encoding="utf-8") as fh:
            _H[chapter] = json.load(fh)
    return float(_H[chapter][key]["value"])


def ho_tag(chapter: int, key: str) -> str:
    ho(chapter, key)
    return _H[chapter][key]["tag"]


def A(name: str):
    return data.reg("cyc59." + name)


def out(name: str) -> str:
    return f"companion/ch59/expected/{name}.txt"


M28 = load(28, "model")
M33 = load(33, "model")
M34 = load(34, "model")

NUC = data.nuclear()
NU = NUC["nuclides"]
AW = {k: v["value"] for k, v in NUC["atomic_weight"].items()}
PH = NUC["photon32"]["nuclides"]
CONC_RHO = NUC["shield_attenuation"]["density_g_cm3"]["concrete"]       # 2.300 g/cm3, NIST via Chapter 34
ME = data.mass_excess

STR = A("structure")
SELF = A("selfshield_unit")
PLAN = A("vault_plan")
EXH = A("exhaust")
TRC = A("concrete_traces")
YR_S = 365.25 * 86400.0


def library_half_life_s(name: str) -> float:
    """Half-life (s) of a nuclide row of the book's decay library (Chapter 22, ENDF/B-VIII.0 MF8/MT457)."""
    for ln in NUC["decay_heat_library"]["table"].splitlines():
        f = ln.strip().split(",")
        if f[0] == name:
            return float(f[3])
    raise KeyError(name)


EU = dict(A("eu152"))
EU["half_life_a_recalled"] = 13.5          # what the first draft recalled; kept ONLY as the labelled comparison (checks.py)
EU["half_life_a"] = library_half_life_s("Eu-152") / YR_S   # OPERATIVE: Chapter 22 library, evaluated (tag a)
ACT = A("activation_profile")
CW = A("cooling_water")
TL = A("transfer_line")
SVC = A("services")
ILK = dict(A("interlock"))
ILK["beta"] = float(data.reg("reliability.common_cause_beta"))   # Chapter 5, A-083, read by name (was typed here)
INS = A("install")
MNT = A("maintenance")
DEC = A("decom")

VAULT = data.reg("ch32.vault")
BEAM = data.reg("ch32.cyclotron_beam")
SRC34 = data.reg("ch34.cyclotron_source")
MAZE34 = data.reg("ch34.maze_door")
SELF34 = data.reg("ch34.self_shielded")
CHAMBER = data.reg("target29.liquid_chamber")
GOALS = data.reg("ch34.goals_fictional")


def lam_half(nuclide: str) -> float:
    """Decay constant (1/s) from the book's evaluated half-life; photon32 first, then nuclides."""
    if nuclide in PH:
        return m.decay_const(PH[nuclide]["half_life_s"])
    hl = NU[nuclide]["half_life"]
    unit = {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0, "a": 365.25 * 86400.0}[hl["unit"]]
    return m.decay_const(hl["value"] * unit)


def concrete_gp():
    """Chapter 33's G-P parameters and mu of concrete at 0.5 MeV (the buildup is tabulated at 0.5 MeV and the
    attenuation at 0.511 MeV: one producer, one step named in the text)."""
    k = "buildup.concrete.0p5MeV"
    pr = dict(b=ho(33, "gp.concrete.0p5MeV.b"), c=ho(33, "gp.concrete.0p5MeV.c"), a=ho(33, "gp.concrete.0p5MeV.a"),
              Xk=ho(33, "gp.concrete.0p5MeV.Xk"), d=ho(33, "gp.concrete.0p5MeV.d"))
    mu = ho(33, "attenuation.concrete.0p511MeV.mu_per_cm_no_coherent")
    return pr, mu


def bfun(X):
    pr, _ = concrete_gp()
    return M33.gp_buildup(np.asarray([X], dtype=float), pr["b"], pr["c"], pr["a"], pr["Xk"], pr["d"])[0]


def source_ch32_total() -> float:
    """Neutron rate of both targets (1/s), Chapter 32's key times the number of targets."""
    return ho(32, "cyclotron.neutron_rate.O18_water_target_after_foil") * float(BEAM["n_beams"])


# ------------------------------------------------------------------ the two neutron sources (settled 2026-12-24)
# Q_WALL: Chapter 34's source, the simulated yield of the WHOLE water target (published, tag b), both targets.
# S_MAIN: Chapter 32's rate of the MAIN reaction only (computed, a lower value), both targets.
I_TOT = float(BEAM["beam_uA"]) * float(BEAM["n_beams"])                  # uA
PPS = I_TOT * 1e-6 / 1.602176634e-19                                      # protons per second
Q_WALL = M34.neutron_source_per_s(I_TOT, SRC34["yield_n_per_p"])
S_MAIN = source_ch32_total()
R_OBS = float(SRC34["r_in_m"]) + 0.3                                      # m, target to the observer without the wall
INTERIOR = [float(x) for x in VAULT["interior_m"]]
V_AIR = INTERIOR[0] * INTERIOR[1] * INTERIOR[2]
GOAL_A, GOAL_B = GOALS["p_zone_a_mSv_per_a"], GOALS["p_zone_b_mSv_per_a"]


def wall_cm(Q=None, h=None, r_in=None, lam=None, goal=None, hours=None) -> float:
    """Chapter 34's own wall function; every argument left out is Chapter 34's value."""
    return M34.vault_thickness_cm(Q_WALL if Q is None else Q, SRC34["h_pSv_cm2"] if h is None else h,
                                  SRC34["r_in_m"] if r_in is None else r_in, SRC34["lambda_cm"] if lam is None else lam,
                                  GOAL_A if goal is None else goal, SRC34["beam_hours_per_year"] if hours is None else hours, 1.0)


def lam_eff(t_cm: float, lam=None) -> float:
    """Wall per factor e of source when the observer moves out with the wall: lam / (1 + 2 lam / r)."""
    L = SRC34["lambda_cm"] if lam is None else lam
    return L / (1.0 + 2.0 * L / (R_OBS * 100.0 + t_cm))


# ------------------------------------------------------------------ published neutrons of the whole water target
PUB = NUC["h218o_neutrons"]                             # Konheiser et al. 2020, two simulations, neutrons per proton and bin (tag b)
_EDGE = np.array(PUB["edges_MeV"], float)


def pub_above(code: str, e_mev: float) -> float:
    """Neutrons per proton above e_mev; the bin that holds e_mev is split evenly."""
    y, lo, hi = np.array(PUB[code], float), _EDGE[:-1], _EDGE[1:]
    return float((y * np.clip((hi - e_mev) / (hi - lo), 0.0, 1.0)).sum())


def pub_total(code: str) -> float:
    return float(np.sum(PUB[code]) + PUB["below_first_edge"][code])


def pub_fold(code: str, e_tab, s_tab) -> float:
    """Sum over the bins of neutrons per proton times the mean cross section of the bin (barn per proton)."""
    return sum(float(y) * m.mean_xs_uniform(float(a), float(b), e_tab, s_tab) for y, a, b in zip(PUB[code], _EDGE[:-1], _EDGE[1:]))


# The room flux of Chapter 32 counts the main reaction only (S_MAIN) with that model's room constant.  With ALL neutrons
# (Q_WALL): the constants measured in rooms, 1.33 and 2.80 (Chapter 32), or the model's own.
PHI = ho(32, "vault.thermal_flux.room_balance")
PHI_ALL = {"measured low": ho(32, "vault.thermal_flux.measured_rule_low") * Q_WALL / S_MAIN,
           "measured high": ho(32, "vault.thermal_flux.measured_rule_high") * Q_WALL / S_MAIN,
           "model": PHI * Q_WALL / S_MAIN}
FLUX_BASIS = (f"room thermal flux {PHI:.3e} (Chapter 32, m; main reaction only).  With ALL neutrons of the water target the measured room constants give "
              f"{PHI_ALL['measured low']:.1e} to {PHI_ALL['measured high']:.1e} and the model's own {PHI_ALL['model']:.1e}: the value stands at the lower edge, "
              "the true one is probably 1 to 2 times it, at most 4")


def save_values(name: str, d: dict) -> None:
    with open(os.path.join(HERE, "expected", f"v_{name}.json"), "w", encoding="utf-8", newline=chr(10)) as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write(chr(10))


def values(name: str) -> dict:
    with open(os.path.join(HERE, "expected", f"v_{name}.json"), encoding="utf-8") as fh:
        return json.load(fh)
