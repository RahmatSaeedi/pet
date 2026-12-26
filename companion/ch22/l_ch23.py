"""Lesson sec-ch22-c-waywigner, cross-chapter check: Chapter 23's delayed-
gamma time behaviour (Way-Wigner, eq-ch23-ww and eq-ch23-ww-on, read BY NAME
from companion/ch23/expected/l_delayed.txt) against this chapter's ENDF/B-VIII.0
summation for the same history (30 d at constant power, Ch 23's A-450 key
ch23.history). Chapter 22 owns decay heat and its gamma part; Chapter 23 owns
photon heating at power and its share of photons (l_capture).

    python companion/ch22/l_ch23.py
"""
import os
import re

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

H23 = data.reg("ch23.history")
T_OP = float(H23["t_operate_d"]) * 86400.0
T_AFTER = [float(x) for x in H23["t_after_s"]]
P0 = c.P_NOM


def ch23_delayed() -> dict:
    """Rows and photon share of Chapter 23's l_delayed output, by name."""
    path = os.path.join(os.path.dirname(c.COMP), "companion/ch23/expected/l_delayed.txt")
    rows, out = {}, {}
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    sect = txt.split("Way-Wigner:")[1].split("photon share")[0]
    for ln in sect.splitlines():
        p = ln.split()
        if len(p) == 4 and re.fullmatch(r"\d+", p[0]):
            rows[float(p[0])] = [float(x) for x in p[1:]]
    out["rows"] = rows
    out["s_ph"] = float(re.search(r"photon share at power \(l_capture\) \.+ ([\d.]+)", txt).group(1))
    out["g_share"] = float(re.search(r"gamma part of delayed energy \.+ ([\d.]+)", txt).group(1))
    bu = txt.split("Build-up during operation")[1].split("after 1e12")[0]
    out["buildup"] = {p[0] + " " + p[1]: float(p[3]) for p in
                      (ln.split() for ln in bu.splitlines()) if len(p) == 4 and p[1] in ("min", "h", "d")}
    return out


def main() -> None:
    w = ch23_delayed()
    net = c.network()
    F = c.fission_rate()
    to = lambda x: x * c.MEV / P0          # noqa: E731  MeV/s -> P/P0
    res = {}
    for lab, mix in (("U-235", c.mix_u235()), ("HRR", c.mix_hrr())):
        N = m.history_inventory(net, mix, [(T_OP, F)])
        res[lab] = c_heat = m.cooling_heat(net, N, np.array(T_AFTER))
        res[lab + "_eq"] = net.heat(m.history_inventory(net, mix, [(m.T_INF, F)]))
        res[lab + "_on"] = {}
        for t_on, k in ((60.0, "1 min"), (3600.0, "1 h"), (86400.0, "1 d"), (T_OP, "30 d")):
            res[lab + "_on"][k] = net.heat(m.history_inventory(net, mix, [(t_on, F)]))
        del c_heat
    s_ph = w["s_ph"]
    r = Report()
    r.line("Chapter 23 (Way-Wigner) against Chapter 22 (ENDF/B-VIII.0 summation)")
    r.line(f"history: {T_OP/86400:.0f} d at constant power (Ch 23 key ch23.history)")
    r.kv("Ch 23 photon share at power (its l_capture)", s_ph, ".4f")
    r.kv("Ch 23 gamma part of delayed energy (const.)", w["g_share"], ".4f")
    rows = []
    for j, t in enumerate(T_AFTER):
        ww = w["rows"][t]
        g = to(res["HRR"][j][1])
        tot = to(res["HRR"][j][2])
        rows.append([t, ww[0], tot, ww[1], g, ww[2], g / s_ph, (g / s_ph) / ww[2]])
    r.line("HRR mixture; 'of photons' = delayed gamma / Ch 23's power-on photons")
    r.table(["t s", "WW P/P0", "sum P/P0", "WW gam", "sum gam", "WW of ph", "sum of ph", "sum/WW"],
            rows, [".0f", ".5f", ".5f", ".5f", ".5f", ".4f", ".4f", ".3f"])
    r.save(c.out("l_ch23_a"))
    r = Report()
    r.line("gamma part of the summation decay power, U-235 alone, and how far")
    r.line("Way-Wigner lies below the summation (base: summation)")
    r.table(["t s", "gamma share", "U-235 sum of ph", "WW below sum %"],
            [[t, res["HRR"][j][1] / res["HRR"][j][2], to(res["U-235"][j][1]) / s_ph,
              100.0 * (1.0 - w["rows"][t][2] / (to(res["HRR"][j][1]) / s_ph))]
             for j, t in enumerate(T_AFTER)], [".0f", ".3f", ".4f", ".1f"])
    r.save(c.out("l_ch23_c"))

    r = Report()
    r.line("Start-up: delayed gamma power after t_on at power / equilibrium")
    eq = res["HRR_eq"][1]
    r.kv("equilibrium delayed gamma (1e13 s), P/P0", to(eq), ".5f")
    r.kv("  as a share of Ch 23's power-on photons", to(eq) / s_ph, ".3f")
    rows = []
    for k, v in res["HRR_on"].items():
        b = v[1] / eq
        rows.append([k, w["buildup"].get(k, float("nan")), b,
                     1.0 - to(eq) / s_ph * (1.0 - b)])
    r.table(["after start", "WW total", "sum gamma", "photon heating x"], rows,
            ["", ".4f", ".4f", ".3f"])
    r.line("(photon heating x = 1 - share x (1 - build-up), Ch 23's start-up form)")
    r.save(c.out("l_ch23_b"))

    # Round 2 (physicist U-12): the gamma range from a fine grid, not from the
    # six sample times. Way-Wigner as printed in Ch 23's l_delayed header.
    tt = np.logspace(1.0, np.log10(3600.0), 241)
    N = m.history_inventory(net, c.mix_hrr(), [(T_OP, F)])
    hg = np.array([to(x[1]) for x in m.cooling_heat(net, N, tt)])
    ww = 0.0622 * (tt ** -0.2 - (tt + T_OP) ** -0.2) * w["g_share"]
    below = 100.0 * (1.0 - ww / hg)
    k1, k0 = int(np.argmax(below)), int(np.argmin(below))
    r = Report()
    r.line("Delayed gamma, 30 d history: Way-Wigner below the summation")
    r.line("(base: summation), on a 241-point log grid from 10 s to 1 h")
    r.line("WW = 0.0622 [t^-0.2 - (t+T)^-0.2] x Ch 23's gamma part")
    r.kv("largest gap, %", below[k1], ".1f")
    r.kv("  at t", tt[k1], ".0f", "s")
    r.kv("smallest gap, %", below[k0], ".1f")
    r.kv("  at t", tt[k0], ".0f", "s")
    r.save(c.out("l_ch23_d"))


if __name__ == "__main__":
    main()
