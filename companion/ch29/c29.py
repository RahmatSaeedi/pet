"""Chapter 29 shared set-up: paths, reaction channels, water properties."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import ROOT, Report, write_csv  # noqa: E402,F401

m = load(29, "model")
M3 = m.M3
R = M3.Reaction
Rg = data.reg


def ch21():
    return load(21, "model")


def water_props(t_c: float) -> dict:
    """Water at 1.7 bar by interpolation of Chapter 13's NIST isobar;
    rho kg/m3, cp J/(kg K), mu Pa s, k W/(m K)."""
    t = Rg("water13.nist_isobar")
    out = {n: float(np.interp(t_c, t["T_C"], t[n]))
           for n in ("rho", "cp", "mu", "k")}
    if out["cp"] < 100:           # table in kJ/(kg K)
        out["cp"] *= 1e3
    return out


# (cross-section key, reaction, product) per target; None: TENDL (p,x) with
# the library's own threshold
NI = {
    "main": ("Ni-64(p,n)Cu-64", R("Ni-64", "p", ["n"], "Cu-64"), "Cu-64"),
    "p2n": ("Ni-64(p,2n)Cu-63", R("Ni-64", "p", ["n", "n"], "Cu-63"), "Cu-63"),
    "others": [
        ("Ni-64(p,a)Co-61", R("Ni-64", "p", ["a"], "Co-61"), "Co-61"),
        ("Ni-62(p,n)Cu-62", R("Ni-62", "p", ["n"], "Cu-62"), "Cu-62"),
        ("Ni-62(p,2n)Cu-61", R("Ni-62", "p", ["n", "n"], "Cu-61"), "Cu-61"),
        ("Ni-61(p,n)Cu-61", R("Ni-61", "p", ["n"], "Cu-61"), "Cu-61"),
        ("Ni-60(p,n)Cu-60", R("Ni-60", "p", ["n"], "Cu-60"), "Cu-60"),
        ("Ni-58(p,x)Ni-57", None, "Ni-57"),
        ("Ni-58(p,x)Co-57", None, "Co-57"),
        ("Ni-58(p,x)Co-56", None, "Co-56"),
        ("Ni-58(p,x)Co-55", None, "Co-55"),
    ],
}
ZN = {
    "main": ("Zn-68(p,n)Ga-68", R("Zn-68", "p", ["n"], "Ga-68"), "Ga-68"),
    "p2n": ("Zn-68(p,2n)Ga-67", R("Zn-68", "p", ["n", "n"], "Ga-67"), "Ga-67"),
    "others": [
        ("Zn-67(p,n)Ga-67", R("Zn-67", "p", ["n"], "Ga-67"), "Ga-67"),
        ("Zn-66(p,n)Ga-66", R("Zn-66", "p", ["n"], "Ga-66"), "Ga-66"),
        ("Zn-67(p,2n)Ga-66", R("Zn-67", "p", ["n", "n"], "Ga-66"), "Ga-66"),
    ],
}
Y = {
    "main": ("Y-89(p,n)Zr-89", R("Y-89", "p", ["n"], "Zr-89"), "Zr-89"),
    "p2n": ("Y-89(p,2n)Zr-88", R("Y-89", "p", ["n", "n"], "Zr-88"), "Zr-88"),
    "others": [],
}
CH = {"Ni": NI, "Zn": ZN, "Y": Y}
