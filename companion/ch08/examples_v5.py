"""Numbers of the v5 worked examples of Chapter 8 that the older programs do
not print. Every line is the hand calculation of an example, done with full
digits; the inputs come from the programs that own them.

    python companion/ch08/examples_v5.py
"""
from __future__ import annotations

import math
import re

from scipy.optimize import brentq

import we2_resonance
import we3_collapse
import we6_nonleakage
import we7_doppler
from common import MASS_RATIO, data, model, nxv
from homayoun.report import Report

OUT = "companion/ch08/expected/"


def printed(path, label):
    """One number from another program's output, by the start of its line."""
    for line in open(OUT + path, encoding="utf-8"):
        if line.startswith(label):
            return float(re.findall(r"\s(-?\d[\d.]*(?:e[-+]\d+)?)", line)[0])
    raise KeyError(label)


def reflector(r):
    """WE 8-1: 20 cm of beryllium or graphite."""
    r.line("WE 8-1: reflector of 20 cm (Lamarsh D, L, tau)")
    rows = []
    tab = data.nuclear()["diffusion_data"]
    for name, D, L, tau in (("water", 0.16, 2.85, 27.0), ("Be", 0.50, 21.0, 102.0), ("graphite", 0.84, 59.0, 368.0)):
        a = 20 + 2.13 * D
        g = 2 * D / L / math.tanh(a / L)
        rows.append([name, a, a / L, g, (1 - g) / (1 + g), math.sqrt(2 * tau)])
    r.table(["material", "a cm", "a/L", "g", "albedo", "sqrt(2 tau)"], rows, ["s", ".2f", ".3f", ".4f", ".3f", ".1f"])
    r.line()


def swap(r):
    """WE 8-3: which constants make the difference between our k and EIR's?"""
    _, t, _, *_ = we3_collapse.solve()
    b = we3_collapse.bench()
    ours = dict(Sa1=t["sig_a"][0], S12=t["S"][0, 1], nuSf1=t["nu_sig_f"][0], Sa2=t["sig_a"][1], nuSf2=t["nu_sig_f"][1])

    def k(f, th):
        R = f["Sa1"] + f["S12"]
        return f["nuSf1"] / R + f["S12"] / R * th["nuSf2"] / th["Sa2"]
    r.line("WE 8-3: k-inf with the fast and the thermal constants of two sets")
    r.table(["fast set", "thermal set", "k-inf"],
            [["ours", "ours", k(ours, ours)], ["ours", "EIR", k(ours, b)], ["EIR", "ours", k(b, ours)], ["EIR", "EIR", k(b, b)]],
            ["s", "s", ".4f"])
    r.kv("ratio of Sigma_a2, ours/EIR", ours["Sa2"] / b["Sa2"], ".3f")
    r.kv("ratio of nuSigma_f2, ours/EIR", ours["nuSf2"] / b["nuSf2"], ".3f")
    r.kv("ratio of Sigma_a1, ours/EIR", ours["Sa1"] / b["Sa1"], ".3f")
    r.line()


def histories(r):
    """WE 8-5: spread of r^2 and the number of histories for a wanted error."""
    r.line("WE 8-5: spread of r^2 (20,000 histories) and histories needed")
    rows = []
    for name, m, se in (("water", 25.8, 0.3), ("graphite", 300.5, 2.0)):
        s = se * math.sqrt(20000) / m
        rows.append([name, m, se, s, 20000 * (se / (0.005 * m)) ** 2])
    r.table(["moderator", "tau", "+-", "spread of r^2 / mean", "n for 0.5 %"], rows, ["s", ".1f", ".1f", ".2f", ".0f"])
    r.kv("the same spread for a Gaussian, sqrt(2/3)", math.sqrt(2 / 3), ".2f")
    r.line()


def size(r):
    """WE 8-6: critical radius of a bare cylinder of height 60 cm."""
    s = we6_nonleakage.solve()
    d = 3.73
    Bz2 = (math.pi / (60 + 2 * d)) ** 2
    cell = 7.7 * 8.1
    r.line("WE 8-6: bare cylinder, H = 60 cm, edge distance 3.73 cm (fast neutrons)")
    r.line("k = k_inf/((1 + B2 tau)(1 + B2 L2))")
    rows = []
    for name, tau in (("simulated", printed("bare_core.txt", "<r^2>/6")), ("age theory", s["rows"][0][1])):
        B2 = brentq(lambda x: s["k_inf"] / ((1 + x * tau) * (1 + x * s["L2"])) - 1, 1e-5, 0.2)
        R = 2.405 / math.sqrt(B2 - Bz2) - d
        rows.append([name, tau, B2, R, math.pi * R * R / cell])
    r.table(["age", "tau cm2", "B2 1/cm2", "R cm", "elements"], rows, ["s", ".1f", ".5f", ".1f", ".0f"])
    r.kv("equivalent radius of the 30-position box", math.sqrt(30 * cell / math.pi), ".1f", "cm")
    r.line()


def warm(r):
    """WE 8-7: fuel temperature rise worth half a dollar."""
    beta = float(data.reg("hrr.beta_eff"))
    r.line("WE 8-7: fuel temperature rise that takes away 0.5 $ (beta_eff 0.007275)")
    rows = [[n, a, 0.5 * beta / abs(a), abs(a) * 100 / beta] for n, a in
            (("homogeneous mixture", -3.80e-5), ("published, ANL", -2.58e-5), ("Chapter 9 lattice", -2.60e-5))]
    r.table(["coefficient", "1/K", "K for 0.5 $", "$ per 100 K"], rows, ["s", ".2e", ".0f", ".2f"])
    r.line()


def capsule(r):
    """WE 8-8: f of water and aluminium mixtures (infinite medium) and the
    epithermal share of Mo-98 capture in them."""
    NAl = model.number_density(2.699, 26.9815)
    al = nxv("Al-27", "sigma_g") * nxv("Al-27", "g_g")
    xiw, Saw = 1.3816, 0.02226
    xia = NAl * model.BARN * nxv("Al-27", "sigma_s_free") * model.xi(MASS_RATIO["Al-27"])
    Saa = NAl * model.BARN * al
    r.line("WE 8-8: water and aluminium, infinite medium")
    r.kv("Al: xi Sigma_s, Sigma_a0", f"{xia:.4f}, {Saa:.5f}", "", "1/cm")
    rows = []
    for w in (1.0, 0.5, 0.2):
        f = (w * xiw + (1 - w) * xia) / (w * Saw + (1 - w) * Saa)
        rows.append([w, w * xiw + (1 - w) * xia, w * Saw + (1 - w) * Saa, f, 51.5 / (f + 51.5)])
    r.table(["water fraction", "xi Sigma_s", "Sigma_a0", "f", "Mo-98 epi share"], rows, [".1f", ".4f", ".5f", ".1f", ".3f"])
    r.line()


def budget(r):
    """WE 8-9: allowed error of k for a reactivity error in dollars."""
    r.line("WE 8-9: error of k for a reactivity error (k 1.692, beta_eff 0.007275)")
    for c in (0.1, 0.02):
        r.kv(f"{c:g} $", c * float(data.reg("hrr.beta_eff")) * 1.69204 ** 2 * 1e5, ".0f", "1e-5")


def main():
    r = Report()
    for f in (reflector, swap, histories, size, warm, capsule, budget):
        f(r)
    r.save(OUT + "examples_v5.txt")


if __name__ == "__main__":
    main()
