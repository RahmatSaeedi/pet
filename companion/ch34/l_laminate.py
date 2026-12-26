"""Lesson j1: laminated barrier (concrete + lead), floors above and below, and
plane-beam versus point-source buildup. Output: expected/l_laminate.txt,
diagrams/data/ch34-laminate.csv"""
from __future__ import annotations

import json
import math
import os

import numpy as np

import common as c
import l_suite as ls
from common import Report, m

N = 100000
GRID_MM = [0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0]


def lead_for_target(bt, conc_cm, order):
    """Lead (mm) so that the two-layer MC transmission equals bt (log-linear
    interpolation on a grid)."""
    bs = []
    for x in GRID_MM:
        layers = [("concrete", conc_cm), ("Pb", x / 10.0)] if order == "conc_first" \
            else [("Pb", x / 10.0), ("concrete", conc_cm)]
        layers = [(a, b) for a, b in layers if b > 0]
        bs.append(m.mc_layers(layers, n=N, seed=11)["B"])
    bs = np.array(bs)
    if bt >= bs[0]:
        return 0.0, bs
    return float(np.interp(math.log(bt), np.log(bs)[::-1], np.array(GRID_MM)[::-1])), bs


def product_rule(bt, conc_cm):
    """Lead (mm) from B_total = B_concrete(x) * B_lead(y), single-slab curves."""
    bc = float(np.exp(np.interp(conc_cm, c.curve("concrete")[0], np.log(c.curve("concrete")[1]))))
    need = bt / bc
    return (c.mc_x(need, "Pb") * 10.0 if need < 1 else 0.0), bc


def point_vs_slab():
    """Ch 33 point-source buildup (by name, 0.5 MeV concrete) against our plane slab."""
    path = os.path.join(c.HERE, "..", "ch33", "expected", "handover.json")
    h = json.load(open(path, encoding="utf-8"))
    # depth in Chapter 33's own mfp: its mu (no coherent scattering), same file as B
    mu = h["attenuation.concrete.0p511MeV.mu_per_cm_no_coherent"]["value"]
    rows = []
    for n_ in (1, 2, 4, 7, 10):
        pt = h[f"buildup.concrete.0p5MeV.at_{n_}mfp"]["value"]
        r_ = m.mc_broad_beam("concrete", n_ / mu, n=N, seed=3)
        sl = r_["B"] * math.exp(n_)
        rows.append((n_, pt, sl, (sl / pt - 1) * 100, r_["se"] / r_["B"] * 100))
    return rows


def main():
    fl = c.r("floors")
    d1 = ls.annual_unshielded_mSv(750)
    rep = Report()
    rep.line("Lesson j1: laminated barriers and floors")
    bt = c.P_B * 2.5 ** 2 / d1
    xc = fl["wall_concrete_cm"]
    rep.kv("target B (wall of WE 34-1)", bt, ".5f")
    rep.kv("existing concrete (cm)", xc, ".1f")
    rep.kv("lead alone, slab MC (mm)", c.mc_x(bt, "Pb") * 10, ".2f")
    pr, bc = product_rule(bt, xc)
    rep.kv("B of the concrete alone (slab MC)", bc, ".4f")
    rep.kv("product rule: lead after existing concrete (mm)", pr, ".2f")
    xl_cf, b_cf = lead_for_target(bt, xc, "conc_first")
    xl_lf, b_lf = lead_for_target(bt, xc, "lead_first")
    rep.line()
    rep.line("lead mm   B(concrete->lead)   B(lead->concrete)")
    for x, a, b in zip(GRID_MM, b_cf, b_lf):
        rep.line(f"{x:7.1f}   {a:16.4f}   {b:16.4f}")
    rep.line()
    rep.kv("lead needed, concrete on the source side (mm)", xl_cf, ".2f")
    rep.kv("lead needed, lead on the source side (mm)", xl_lf, ".2f")
    rep.kv("product-rule excess vs concrete-first (mm)", pr - xl_cf, ".2f")
    rep.kv("product-rule excess vs lead-first (mm)", pr - xl_lf, ".2f")
    data_rows = np.column_stack([GRID_MM, b_cf, b_lf])
    np.savetxt(os.path.join(c.ROOT, "diagrams", "data", "ch34-laminate.csv"), data_rows,
               delimiter=",", header="pb_mm,conc_first,lead_first", comments="")
    rep.line()
    rep.line("Floors (A-673 geometry): distance, B, existing slab B, lead on top")
    H, hs = fl["storey_height_m"], fl["source_height_m"]
    for name, d, occ in (("above", H - hs + fl["point_above_m"], fl["occ_above"]),
                         ("below", hs + H - fl["point_below_m"], fl["occ_below"])):
        b = c.P_B * d ** 2 / (occ * d1)
        slab = m.mc_layers([("concrete", fl["slab_concrete_cm"])], n=N, seed=5)["B"]
        need = b / slab if b < slab else 1.0
        verdict = "slab alone: dose under the teaching goal" if b >= slab else "lead needed, B_Pb=%.3f" % need
        rep.line(f"{name:6s} d={d:4.2f} m  T={occ:4.2f}  B={b:7.4f}  slab B={slab:7.4f}")
        rep.line(f"       {verdict}")
    rep.line("same floors if the goal were 10x tighter (P_B/10):")
    for name, d, occ in (("above", H - hs + fl["point_above_m"], fl["occ_above"]),
                         ("below", hs + H - fl["point_below_m"], fl["occ_below"])):
        b = c.P_B / 10 * d ** 2 / (occ * d1)
        slab = m.mc_layers([("concrete", fl["slab_concrete_cm"])], n=N, seed=5)["B"]
        need = b / slab
        xl = c.mc_x(need, "Pb") * 10 if need < 1 else 0.0
        rep.line(f"{name:6s} B={b:7.4f} lead on the slab, product rule: {xl:5.2f} mm")
    rep.line()
    rep.line("Plane-beam slab versus Chapter 33 point-source buildup (concrete, 0.5 MeV)")
    rep.kv("mu used for depth, Ch 33, no coherent (1/cm)",
           json.load(open(os.path.join(c.HERE, "..", "ch33", "expected",
                                       "handover.json"), encoding="utf-8"))
           ["attenuation.concrete.0p511MeV.mu_per_cm_no_coherent"]["value"], ".6f")
    rep.kv("this chapter's mu, total with coherent (1/cm)", m.mu_lin("concrete"), ".6f")
    rep.line("(Chapter 33 table is at 0.5 MeV; slab MC here at 0.511 MeV)")
    rep.line(f"histories per depth: n = {N}; se = relative std. error of B_slab")
    rep.line("mfp   B_point   B_slab   slab/point-1 (%)   se (%)")
    for n_, pt, sl, d_, se_ in point_vs_slab():
        rep.line(f"{n_:3d} {pt:9.3f} {sl:8.3f} {d_:10.1f} {se_:16.1f}")
    rep.save("companion/ch34/expected/l_laminate.txt")


if __name__ == "__main__":
    main()
