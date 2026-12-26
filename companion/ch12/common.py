"""Chapter 12 shared inputs: the three six-group data sets and the benchmark
transient specification, read from the data files in one place."""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch12/model.py)


def us(x: float) -> float:
    return x * 1e-6


def Lam_hrr() -> float:
    """HRR prompt generation time, s (ANL, LEU)."""
    return us(data.reg("hrr.generation_time"))


def beta_eff() -> float:
    """The book's dollar: 1 $ = hrr.beta_eff (Ch 11)."""
    return float(data.reg("hrr.beta_eff"))


def hrr_published() -> "model.Kin":
    """ANL effective six-family data exactly as printed in TECDOC-643
    (sum of beta_i = 0.0072753, the printed beta_eff rounded)."""
    return model.make_set("HRR (ANL, LEU)", data.reg("hrr_kin12.beta_i_leu"),
                          data.reg("hrr_kin12.lambda_leu"), Lam_hrr())


def hrr() -> "model.Kin":
    """ANL effective six-family data of the LEU BOL core (TECDOC-643), with
    the beta_i scaled by 0.007275/0.0072753 so that their sum is exactly the
    book's dollar (D-905: one dollar, 0.007275, in every program)."""
    k = hrr_published()
    return model.make_set(k.name, k.b * beta_eff() / k.beta, k.lam, k.Lam)


def hrr_heu() -> "model.Kin":
    return model.make_set("HEU (ANL)", data.reg("hrr_kin12.beta_i_heu"),
                          data.reg("hrr_kin12.lambda_heu"),
                          us(data.reg("hrr_kin12.generation_time_heu")))


def _fission(nuc: str) -> dict:
    return data.nuclear()["neutron_xs"]["fission"][nuc]


def nu_d(nuc: str, E_eV: float) -> float:
    tab = np.array(_fission(nuc)["delayed_endf8"]["nu_d"]["value"], float)
    return float(np.interp(E_eV, tab[:, 0], tab[:, 1]))


def nu_total(nuc: str) -> float:
    """Total nu-bar: U-235 thermal (Ch 6), U-238 at 2 MeV (Ch 9)."""
    if nuc == "U-235":
        return float(_fission("U-235")["nu_bar_thermal"]["value"])
    return float(data.nuclear()["lattice_ch09"]["U-238"]["nu_bar_2MeV"]["value"])


def beta_nuclide(nuc: str) -> float:
    """Physical (unweighted) delayed fraction nu_d/nu: U-235 thermal,
    U-238 at 2 MeV."""
    E = 1.0e-5 if nuc == "U-235" else 2.0e6
    return nu_d(nuc, E) / nu_total(nuc)


def endf8(nuc: str = "U-235", Lam: float | None = None) -> "model.Kin":
    d = _fission(nuc)["delayed_endf8"]
    return model.from_abundances(f"{nuc} ENDF/B-VIII.0", d["a"]["value"],
                                 d["lambda"]["value"], beta_nuclide(nuc),
                                 Lam_hrr() if Lam is None else Lam)


def keepin(Lam: float | None = None) -> "model.Kin":
    d = _fission("U-235")["delayed_keepin"]
    return model.make_set("U-235 Keepin", d["beta_i"]["value"], d["lambda"]["value"],
                          Lam_hrr() if Lam is None else Lam)


def sets() -> list:
    return [hrr(), endf8(), keepin()]


def spectra():
    """U-235 delayed group spectra (ENDF/B-VIII.0): list of (E_eV, chi)."""
    s = _fission("U-235")["delayed_endf8"]["spectra"]
    return [(np.array(s[f"g{i}"]["E_eV"], float), np.array(s[f"g{i}"]["chi"], float))
            for i in range(1, 7)]


def ch08_common():
    """Chapter 8's common module (age tables, HRR-like cell mixture), loaded
    without leaving companion/ch08 on sys.path."""
    from homayoun.chapters import load
    before = list(sys.path)
    mod = load(8, "common")
    sys.path[:] = [p for p in sys.path if p in before]
    return mod


def ch08_thermal_sigma_a() -> float:
    """Sigma_a of the thermal group in Chapter 8's HRR-like mixture, 1/cm:
    Maxwellian spectrum of the cell temperature. Read by name from the row
    Sigma_a2 of companion/ch08/expected/we3_collapse.txt (@tbl-ch08-we3)."""
    path = os.path.join(os.path.dirname(HERE), "ch08", "expected", "we3_collapse.txt")
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            w = line.split()
            if w and w[0] == "Sigma_a2":
                return float(w[1])
    raise KeyError("Sigma_a2 is not in Chapter 8's we3_collapse.txt")


def ch14_fission_shares() -> dict:
    """Share of each fissile nuclide in all fissions of the benchmark core,
    end of cycle: Chapter 14's hand-over keys fission_share.core_eol.*"""
    import json
    path = os.path.join(os.path.dirname(HERE), "ch14", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        h = json.load(fh)
    return {n: h[f"fission_share.core_eol.{n}"]["value"]
            for n in ("U-235", "U-238", "Pu-239", "Pu-241")}


def dollars(rho: float, k=None) -> float:
    return rho / (beta_eff() if k is None else k.beta)


def spec(key: str):
    return data.reg(f"hrr_kin12.{key}")
