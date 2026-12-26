"""The added xenon by a second method (lesson sec-ch14-e-place).

A Monte Carlo calculation made for this book (research/ch14-montecarlo) put the
xenon of the hour 8.4 after a shutdown into 125 blocks of one eighth of the
core, once with every atom in its place and once with the same atoms spread
evenly over the fuel. Its results stand in the register with their standard
errors; this program reads them by name, puts them beside the diffusion model
and beside the one-point value of the chapter, and prints the comparison.

Shared by both methods: the xenon distributions (iodine follows the local
power; yields; mean flux; uniform burnup inside an element). Not shared: cross
sections, transport against diffusion, plates against mixed cells.
Not run: 14 h after the shutdown, and the burnup map of the end of the cycle.

Reads expected/l_xe3d.txt (l_xe3d.py is run by hand).
"""
from __future__ import annotations

import os
import re

import common as c
import l_coreworth as cw
import lib_de
from homayoun.report import ROOT, Report

PCM = lib_de.PCM
XE3D = os.path.join(ROOT, "companion", "ch14", "expected", "l_xe3d.txt")


def stored() -> str:
    with open(XE3D, encoding="utf-8") as fh:
        return fh.read()


def number(key: str) -> float:
    """The value that l_xe3d.py printed behind a name."""
    return float(re.search(re.escape(key) + r" \.+ ([\d.]+)", stored())[1])


def peaks() -> dict:
    """Added xenon at the peak from the table of l_xe3d.py (pcm)."""
    text = stored()
    names = ("one", "fine", "coarse", "corrected", "even")
    out = {}
    for st in ("bol", "eol"):
        m = re.search(rf"peak {st.upper()}" + r"\s+(\d+)" * 5, text)
        out[st] = dict(zip(names, (float(v) for v in m.groups())))
    return out


def compare() -> dict:
    """Monte Carlo against the one-point value and both graphite constants."""
    mc, df = c.reg14("xe_added_monte_carlo"), c.reg14("xe_added_diffusion_blocks")
    p = peaks()["bol"]
    s = cw.state("bol")
    one = s["worth"] * (s["ratio"] - 1.0) * PCM
    flat = df["full_pcm"] / df["position_pcm"]        # blocks flatten the xenon
    full = mc["position_pcm"] * flat
    unc = mc["position_unc"]
    corrected = p["corrected"] + p["fine"] - p["coarse"]       # on the fine mesh
    return dict(mc=mc, df=df, one=one, flat=flat, full=full, p=p,
                over_one=mc["position_pcm"] / one, full_over_one=full / one,
                fine_over_one=p["fine"] / one, low=1.0 - one / p["fine"],
                far_published=(p["fine"] - full) / (unc * flat),
                corrected=corrected, corrected_over_one=corrected / one,
                far_corrected=(corrected - full) / (unc * flat))


def main() -> None:
    q, eq = compare(), c.reg14("xe_worth_monte_carlo")
    mc, df = q["mc"], q["df"]
    r = Report()
    r.line("Xenon in 125 blocks of one eighth of the core, start of the cycle")
    r.line("(worths in pcm, positive size; +- is one standard error)")
    r.table(["quantity", "Monte Carlo", "+-", "diffusion"], [
        ["equilibrium xenon", eq["worth_pcm"], eq["worth_unc"], df["worth_pcm"]],
        ["added at 8.4 h, in its place", mc["position_pcm"], mc["position_unc"],
         df["position_pcm"]],
        ["added, the same atoms evenly", mc["even_pcm"], mc["even_unc"],
         df["even_pcm"]],
        ["difference of the two", mc["difference_pcm"], mc["difference_unc"],
         df["position_pcm"] - df["even_pcm"]]], ["", ".0f", ".0f", ".0f"])
    r.line()
    r.table(["ratio", "Monte Carlo", "+-", "diffusion"], [
        ["added in its place / evenly", mc["ratio"], mc["ratio_unc"], df["ratio"]],
        ["one added atom / one equilibrium atom", mc["per_atom"],
         mc["per_atom_unc"], df["per_atom"]]], ["", ".3f", ".3f", ".3f"])
    r.kv("equilibrium xenon, worth / share", f"{eq['factor']:.2f} +- {eq['factor_unc']:.2f}")
    r.line()
    r.line("Against the one-point value of the chapter, start of the cycle")
    r.kv("one-point value", q["one"], ".0f", "pcm")
    r.kv("Monte Carlo over one-point", q["over_one"], ".3f")
    r.kv("blocks: full distribution over blocks", q["flat"], ".3f")
    r.kv("Monte Carlo, with that factor", q["full"], ".0f", "pcm")
    r.kv("  over one-point", q["full_over_one"], ".3f")
    r.kv("l_xe3d.py over one-point", q["fine_over_one"], ".3f")
    r.kv("  so the one-point value is low by", 100 * q["low"], ".0f", "%")
    r.line()
    r.line("Which graphite constant in l_xe3d.py? (full distribution)")
    keys = ("added at the peak, 3-D over the same atoms evenly, BOL",
            "the same, corrected graphite")
    ratio = [number(k) for k in keys]
    k_core = [float(re.search(r"^BOL +[\d.]+ +([\d.]+)", stored(), re.M)[1]),
              number("k with equilibrium xenon, corrected graphite, BOL")]
    r.table(["", "added", "over one-point", "over evenly", "k"], [
        ["Monte Carlo", q["full"], q["full_over_one"], mc["ratio"] * q["flat"],
         eq["k_with_xenon"]],
        ["published constant", q["p"]["fine"], q["fine_over_one"], ratio[0], k_core[0]],
        ["corrected constant", q["corrected"], q["corrected_over_one"], ratio[1],
         k_core[1]]], ["", ".0f", ".3f", ".3f", ".4f"])
    r.line("k of the corrected constant: coarse mesh, about 0.005 below the fine one")
    r.kv("published: distance of the worth", q["far_published"], ".1f", "standard errors")
    r.kv("corrected: distance of the worth", q["far_corrected"], ".1f", "standard errors")
    far = [(x / q["flat"] - mc["ratio"]) / mc["ratio_unc"] for x in ratio]
    r.kv("published: distance of the ratio", far[0], ".1f", "standard errors")
    r.kv("corrected: distance of the ratio", far[1], ".1f", "standard errors")
    r.line("The added worth and its ratio speak for the published constant, k for the")
    r.line("corrected one: the test is about xenon, not about graphite.")
    r.save("companion/ch14/expected/l_xemc.txt")


if __name__ == "__main__":
    main()
