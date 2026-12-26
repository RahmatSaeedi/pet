"""Chapter 25 shared scenarios: every route is built here from the register,
the nuclear data and Chapter 10's hand-over, so no program types a constant.

Routes (all irradiated in the HRR flux trap unless a position is passed):
  lu_direct   Lu-175 -> Lu-176 -> Lu-177 / Lu-177m           (carrier added)
  yb_route    Yb-174 -> Yb-175 -> Lu-175 (stable) and
              Yb-176 -> Yb-177 -> Lu-177                      (no carrier added)
  te_route    Te-130 -> Te-131m / Te-131 -> I-131
  cu_thermal  Cu-63(n,g)Cu-64      cu_fast  Zn-64(n,p)Cu-64
  mo_route    Mo-98(n,g)Mo-99
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

from homayoun import data  # noqa: E402
from homayoun.report import Report  # noqa: E402
import model as m  # noqa: E402  (companion/ch25/model.py)

DAY, HOUR, BARN, NA = m.DAY, m.HOUR, m.BARN, m.NA
PCT_ZN64_NP_MB = 38.15          # Chapter 6 WE 6-9, fission-spectrum average


def reg(key):
    return data.reg("ch25." + key)


def pos(name: str = "trap") -> dict:
    return m.positions()[name]


def fa(x) -> str:
    return str(x).translate(str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹"))


# ------------------------------------------------------------ rates (1/s)
def xsd(nuc):
    """(sigma0, I0, g) of a nuclide from Chapter 6 data (g = 1 unless given)."""
    x = data.nuclear()["neutron_xs"]["nuclides"][nuc]
    g = float(x["g_g"]["value"]) if "g_g" in x else 1.0
    return float(x["sigma_g"]["value"]), float(x["I_g"]["value"]), g


def r_ng(nuc: str, position: str = "trap", g: float | None = None) -> float:
    s0, i0, gg = xsd(nuc)
    if nuc == "Lu-176" and g is None:
        gg = m.lu176_g()          # rebuilt from resonances, as Chapter 6
    return m.rate_capture(s0, i0, gg if g is None else g, pos(position))


def r_burn(sigma_b: float, position: str = "trap") -> float:
    """Burn-out rate of a product whose only datum is a thermal cross section
    (2200 m/s, paired with phi_th); epithermal burn-out is neglected (U-240)."""
    return sigma_b * BARN * pos(position)["phi_th"]


# ------------------------------------------------------------ scenarios
def lu_direct(position: str = "trap", sigma177: float | None = None) -> dict:
    p = pos(position)
    g = m.lu176_g()
    s0, i0, _ = xsd("Lu-176")                         # Atlas sigma0, I0 (a)
    r176 = m.rate_capture(s0, i0, g, p)               # Lu-176 -> Lu-177 + 177m
    bm = m.act("lu177m_formation_over_total")
    s177 = m.act("sigma_lu177") if sigma177 is None else sigma177
    burn = s177 * BARN * p["phi_th"]
    r175 = r_ng("Lu-175", position)
    il = data.reg("ch25.lu_direct")
    return dict(position=position, p=p, g=g, r176=r176, bm=bm, burn=burn,
                r175=r175, lam177=m.lam("Lu-177"), lam177m=m.lam("Lu-177m"),
                it_br=data.branch("Lu-177m", "IT"),
                theta176=float(il["theta176"]), mass_mg=float(il["element_mass_mg"]),
                t_irr=float(il["t_irr_d"]) * DAY, sigma177=s177)


def lu_atoms(sc: dict, enrich: float | None = None) -> dict:
    """Atoms of Lu-176 and Lu-175 in the element target (mass sc mass_mg)."""
    th = sc["theta176"] if enrich is None else enrich
    n_tot = sc["mass_mg"] * 1e-3 * NA / m.element_weight("Lu")
    return dict(n_total=n_tot, n176=n_tot * th, n175=n_tot * (1.0 - th))


def lu_left(n) -> dict:
    """The LUTETIUM of the direct route at one moment: n = [Lu-175, Lu-176,
    Lu-177, Lu-177m] from lu_network. Hafnium (Hf-177 by decay, Hf-178 after
    burn-out, Hf-176 from the 3.7 h isomer of Lu-176) is another element and is
    not counted. Returns the atoms, the mass in mg (real nuclide masses) and
    the atom fraction x177 of Lu-177 in it."""
    atoms = float(n[0] + n[1] + n[2] + n[3])
    mass = (n[0] * m.molar("Lu-175") + n[1] * m.molar("Lu-176")
            + (n[2] + n[3]) * m.molar("Lu-177")) / NA * 1e3
    return dict(atoms=atoms, mass_mg=float(mass), x177=float(n[2]) / atoms)


def sa_lu_left(n) -> float:
    """Specific activity of the element, GBq of Lu-177 per mg of the lutetium
    that is still lutetium at that moment."""
    return float(n[2]) * m.lam("Lu-177") / lu_left(n)["mass_mg"] / 1e9


def lu_network(sc: dict, with_ingrowth: bool = True) -> "m.Network":
    """Nodes: 0 Lu-175, 1 Lu-176, 2 Lu-177, 3 Lu-177m."""
    r176, bm = sc["r176"], sc["bm"]
    cap_removal = [sc["r175"], r176, sc["burn"], 0.0]
    feed = {(1, 2): r176 * (1 - bm), (1, 3): r176 * bm}
    if with_ingrowth:
        # only the ground-state branch of Lu-175 capture makes Lu-176; 87 %
        # goes to the 3.7 h isomer Lu-176m, which beta-decays to Hf-176
        # (ENSDF thermal (n,gamma) evaluation, nuclear.d/ch25.yml)
        feed[(0, 1)] = sc["r175"] * (1.0 - m.act("lu175_isomer_population"))
    dfeed = {(3, 2): sc["lam177m"] * sc["it_br"]}
    return m.Network(["Lu-175", "Lu-176", "Lu-177", "Lu-177m"],
                     [0.0, 0.0, sc["lam177"], sc["lam177m"]],
                     cap_removal, feed, dfeed)


def yb_scenario(position: str = "trap") -> dict:
    p = pos(position)
    yb = data.reg("ch25.yb_indirect")
    r176 = m.rate_capture(*xsd("Yb-176"), p)                # Yb-176 -> Yb-177
    r174 = m.act("sigma_yb174") * BARN * p["phi_th"]          # thermal only
    s177 = m.act("sigma_lu177")
    return dict(position=position, p=p, r176=r176, r174=r174,
                lam_yb177=m.lam("Yb-177"), lam_yb175=m.lam("Yb-175"),
                lam177=m.lam("Lu-177"), burn=s177 * BARN * p["phi_th"],
                th176=float(yb["theta176"]), th174=float(yb["theta174"]),
                mass_mg=float(yb["element_mass_mg"]),
                t_irr=float(yb["t_irr_d"]) * DAY)


def yb_atoms(sc: dict) -> dict:
    n_tot = sc["mass_mg"] * 1e-3 * NA / m.element_weight("Yb")
    return dict(n_total=n_tot, n176=n_tot * sc["th176"], n174=n_tot * sc["th174"])


def yb_network(sc: dict) -> "m.Network":
    """Nodes: 0 Yb-176, 1 Yb-177, 2 Lu-177, 3 Yb-174, 4 Yb-175, 5 Lu-175."""
    cap_removal = [sc["r176"], 0.0, sc["burn"], sc["r174"], 0.0, 0.0]
    feed = {(0, 1): sc["r176"], (3, 4): sc["r174"]}
    dfeed = {(1, 2): sc["lam_yb177"], (4, 5): sc["lam_yb175"]}
    return m.Network(["Yb-176", "Yb-177", "Lu-177", "Yb-174", "Yb-175", "Lu-175"],
                     [0.0, sc["lam_yb177"], sc["lam177"], 0.0, sc["lam_yb175"], 0.0],
                     cap_removal, feed, dfeed)


def te_scenario(position: str = "trap", i131_sigma: float | None = None) -> dict:
    p = pos(position)
    te = data.reg("ch25.te_target")
    r130 = m.rate_capture(*xsd("Te-130"), p)   # g = 1.001 from the data
    fm = m.act("te131m_fraction")
    s131 = m.act("sigma_i131") if i131_sigma is None else i131_sigma
    return dict(position=position, p=p, r130=r130, fm=fm,
                burn_i=s131 * BARN * p["phi_th"],
                lam_m=m.lam("Te-131m"), lam_g=m.lam("Te-131"),
                lam_i=m.lam("I-131"),
                br_b=data.branch("Te-131m", "B-"),
                br_it=data.branch("Te-131m", "IT"),
                teo2_g=float(te["teo2_mass_g"]), t_irr=float(te["t_irr_d"]) * DAY)


def te_atoms(sc: dict) -> float:
    """Te-130 atoms in the TeO2 target (natural tellurium)."""
    mm = m.element_weight("Te") + 2.0 * m.element_weight("O")
    return sc["teo2_g"] * NA / mm * data.abundance("Te-130")


def te_network(sc: dict) -> "m.Network":
    """Nodes: 0 Te-130, 1 Te-131m, 2 Te-131, 3 I-131."""
    r, fm = sc["r130"], sc["fm"]
    feed = {(0, 1): r * fm, (0, 2): r * (1 - fm)}
    dfeed = {(1, 2): sc["lam_m"] * sc["br_it"], (1, 3): sc["lam_m"] * sc["br_b"],
             (2, 3): sc["lam_g"]}
    return m.Network(["Te-130", "Te-131m", "Te-131", "I-131"],
                     [0.0, sc["lam_m"], sc["lam_g"], sc["lam_i"]],
                     [r, 0.0, 0.0, sc["burn_i"]], feed, dfeed)


def yb_lutetium_mass_mg(n) -> float:
    """Mass (mg) of the lutetium of the Yb route, n from yb_network: almost
    pure Lu-177 with a little Lu-175, so the real nuclide masses are used and
    not the atomic weight of natural lutetium."""
    return float(n[2] * m.molar("Lu-177") + n[5] * m.molar("Lu-175")) / NA * 1e3


def sa_ratio_yb(n) -> float:
    """SA of the separated lutetium of the Yb route / carrier-free SA."""
    return (float(n[2]) * m.lam("Lu-177") / 1e9 / yb_lutetium_mass_mg(n)
            / sa_free_gbq_per_mg("Lu-177"))


def cu_scenario(position: str = "trap") -> dict:
    p = pos(position)
    cu = data.reg("ch25.cu_targets")
    r63 = r_ng("Cu-63", position)
    fast = m.fast_flux_core() * float(data.reg("ch25.fast_share"))
    r_np = PCT_ZN64_NP_MB * 1e-3 * BARN * fast
    return dict(position=position, p=p, r63=r63, r_np=r_np, fast=fast,
                lam64=m.lam("Cu-64"), cu_mg=float(cu["cu_mass_mg"]),
                zn_mg=float(cu["zn_mass_mg"]), t_irr=float(cu["t_irr_d"]) * DAY)


def sa_free_gbq_per_mg(nuc: str) -> float:
    """Carrier-free specific activity in GBq per mg of the nuclide."""
    return m.carrier_free_sa(nuc) * 1e-3 / 1e9


def gbq(a_bq) -> float:
    return a_bq / 1e9
