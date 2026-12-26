"""Chapter 24: the plate puzzle of the opening page, the revised Kim relation,
and the plot data of the figures that explain the lessons.

Outputs: l_plate.txt (metal lost, oxide gained, meat swollen: what is left of
the water channel), l_kim.txt (the relation of Kim et al. 2020 against its own
table and at the plates of the benchmark core), CSVs for the figures
ch24-arrhenius, ch24-loglog, ch24-oxide-band, ch24-kim, ch24-swelling,
ch24-arc and ch24-concrete.

    python companion/ch24/lessons_j.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, write_csv, model, read_row, core_fast_spectrum, edges, endf
import lessons_e

SWELL = "companion/ch24/expected/l_swelling.txt"
WE6 = "companion/ch24/expected/we6_swelling.txt"
K0 = 273.15


def meat_swelling() -> dict[str, float]:
    """Plate swelling at discharge, read by name from the owner lessons."""
    row = read_row(SWELL, "U3Si2")
    mean, mean_pct = float(row[4]), float(row[5])
    for line in open(_abs(WE6), encoding="utf-8"):
        if line.startswith("hot spot"):
            hot, hot_pct = float(line.split()[-2]), float(line.split()[-1])
    return {"mean": mean, "hot": hot, "mean_pct": mean_pct, "hot_pct": hot_pct}


def _abs(rel: str) -> str:
    import os
    from common import ROOT
    return os.path.join(ROOT, rel)


def plate(out: dict) -> Report:
    f = R("materials24.griess_facts")["oxide_per_penetration"]
    gap = R("hrr.water_channel") * 1e3
    sw = meat_swelling()
    r = Report()
    r.line("The plate puzzle: thickness of one plate at discharge (both faces)")
    r.kv("oxide formed per metal eaten (Griess)", f, ".1f")
    r.kv("water channel", gap, ".0f", "um")
    rows = []
    for lab, ox, meat in (
            ("hot spot, upper oxide", out[("hot", "5.7-7.0")][1], sw["hot"]),
            ("mean plate, upper oxide", out[("mean", "5.7-7.0")][1], sw["mean"]),
            ("hot spot, lower oxide", out[("pawel", "hot")], 0.0)):
        b = model.plate_growth_um(ox, f, meat)
        rows.append([lab, -b["metal_lost"], b["oxide"], b["meat"], b["net"], 100 * b["net"] / gap])
    r.table(["place", "metal", "oxide", "meat", "net um", "% channel"], rows,
            ["", "+.1f", "+.1f", "+.1f", "+.1f", "+.2f"])
    r.line("lower oxide: pores of the meat are assumed to take up all its swelling")
    # hand-over to Chapters 20 and 21: the narrowing of the plate gap in
    # named parts, each on its basis (one plate thickness = one gap decrease)
    r.line("hand-over: decrease of the plate gap, % of the water channel")
    r.line("  hot-spot bound: wall T of the hot channel (1.4 x 1.5 x 1.2) for")
    r.line("  all hours, swelling at 1.4 x 1.311 x the discharge fission density")
    r.line("  mean plate: mean wall T, element-average fission density")
    r.line("  oxide: Griess pH 5.7-7.0, both faces, net of the metal consumed")
    # the swelling share is read as its owner (f-swelling, WE 24-6) prints it
    for lab, row, sp in (("hot-spot bound", rows[0], sw["hot_pct"]),
                         ("mean plate", rows[1], sw["mean_pct"])):
        r.kv(f"gap decrease, {lab}: meat swelling", sp, ".2f", "%")
        r.kv(f"gap decrease, {lab}: oxide net of metal", 100 * (row[1] + row[2]) / gap, ".2f", "%")
        r.kv(f"gap decrease, {lab}: total", 100 * row[4] / gap, ".2f", "%")
    ox = out[("hot", "5.7-7.0")][1]
    r.kv("metal lost per face at the hot spot", ox / f, ".1f", "um")
    r.kv("cladding left of 380 um", 380.0 - ox / f, ".0f", "um")
    r.kv("if all the oxide flaked off: net", sw["hot"] - 2 * ox / f, "+.1f", "um")
    return r


def kim(out: dict) -> Report:
    c = R("materials24.kim2020")
    data = R("materials24.kim2020_data")
    r = Report()
    r.line("Revised Kim relation (2020) against its own table of reactor tests")
    rows, csv = [], []
    for name, d in data.items():
        x = model.kim_thickness_um(d["steps"], d["v"], c)
        rows.append([name, d["measured"], d["err"], d["griess"], d["kim"], x])
        csv.append([d["measured"], d["err"], d["griess"], d["kim"], round(x, 2)])
    r.table(["test", "measured", "+-", "Griess", "Kim (paper)", "Kim (here)"], rows,
            ["", ".0f", ".0f", ".0f", ".0f", ".1f"])
    write_csv("diagrams/data/ch24-kim.csv", ["measured", "err", "griess", "kim", "here"], csv)
    s = out["state"]
    days = out["res_h"] / 24.0
    r.line("Benchmark plates over the fuel residence")
    rows, csv = [], []
    for ph in np.arange(5.0, 7.01, 0.1):
        x = [model.kim_thickness_um([[days, t, q, ph]], s["v"], c) for t, q in (
            (s["ts_hot"], s["q_hot"] / 1e6), (s["ts_mean"], s["q_mean"] / 1e6))]
        p = model.kim_exponent(s["ts_hot"] + K0, ph, c)
        csv.append([round(float(ph), 2), round(x[0], 3), round(x[1], 3)])
        if abs(ph * 2 - round(ph * 2)) < 1e-6:
            rows.append([f"{ph:.1f}", p, x[0], x[1]])
    r.table(["pH", "power p (hot)", "hot spot um", "mean plate um"], rows, ["", ".2f", ".1f", ".1f"])
    r.kv("channel velocity", s["v"], ".2f", "m/s")
    r.line("velocity range of the relation 3-20 m/s; of the seven tests 6.6-12 m/s")
    write_csv("diagrams/data/ch24-oxide-ph.csv", ["pH", "hot", "mean"], csv)
    return r


def figure_data(out: dict) -> None:
    # Arrhenius line through two temperatures (jump rate of a vacancy)
    v = R("materials24.al_vacancy_eV")
    em = v["E_m"] if isinstance(v, dict) and "E_m" in v else 0.65
    rows = []
    for t in (30, 40, 50, 60, 80, 100, 120):
        rows.append([round(1000.0 / (t + K0), 4), model.arrhenius(1e13, em, t + K0), t])
    write_csv("diagrams/data/ch24-arrhenius.csv", ["invT", "rate", "T"], rows)
    # log-log growth of the oxide: Griess hot spot and Pawel hot spot
    s = out["state"]
    g, pw = R("materials24.griess"), R("materials24.pawel")
    rows, band = [], []
    for t in np.geomspace(24, 12000, 40):
        xg = model.griess_thickness_um(t, s["ts_hot"] + K0, g["a_mil"][1], g["p"], g["b_K"])
        xp = model.pawel_thickness_um(t, s["tb_hot"] + K0, s["q_hot"] / 1e6, 0.0, pw["n"], pw["k0"],
                                      pw["b_K"], pw["flux_coeff_K_per_MW_m2"])
        lin = model.griess_thickness_um(out["cyc_h"], s["ts_hot"] + K0, g["a_mil"][1], g["p"],
                                        g["b_K"]) * t / out["cyc_h"]
        rows.append([round(float(t), 2), round(xg, 4), round(xp, 5), round(lin, 4)])
    write_csv("diagrams/data/ch24-loglog.csv", ["h", "griess", "pawel", "linear"], rows)
    # swelling of the plate with burnup (linear in fission density), hot and mean
    sw = meat_swelling()
    write_csv("diagrams/data/ch24-swelling.csv", ["B", "mean", "hot"],
              [[b, round(sw["mean"] * b / 50.0, 3), round(sw["hot"] * b / 50.0, 3)] for b in (0, 10, 20, 30, 40, 50)])
    # arc-dpa efficiency against damage energy
    fe, b_al = R("materials24.arcdpa_fe"), R("materials24.arcdpa_c_al")
    c_al = b_al["c"] if isinstance(b_al, dict) else b_al
    rows = []
    for t in np.geomspace(0.05, 300, 60):
        rows.append([round(float(t), 4), round(float(model.arc_efficiency(t * 1e3, 40.0, fe["b"], fe["c"])), 4),
                     round(float(model.arc_efficiency(t * 1e3, 25.0, -1.0, c_al)), 4)])
    write_csv("diagrams/data/ch24-arc.csv", ["T_keV", "fe", "al"], rows)
    # gas pressure and surface pressure of a bubble
    gam = R("materials24.al_surface_energy")
    gam = gam["value"] if isinstance(gam, dict) else gam
    rows = [[round(float(d), 4), round(model.laplace_pressure(gam, d * 0.5e-6) / 1e6, 3)]
            for d in np.geomspace(0.05, 5, 40)]
    write_csv("diagrams/data/ch24-bubble.csv", ["d_um", "p_MPa"], rows)
    # fast flux through pool water in front of concrete (removal)
    rows = [[x, round(math.exp(-0.0998 * x), 12)] for x in range(0, 151, 5)]
    write_csv("diagrams/data/ch24-concrete.csv", ["cm", "ratio"], rows)
    # the fast group per unit lethargy (normalised to its largest bin), for the three cuts
    sp, eg = core_fast_spectrum("bol"), edges()
    u = np.asarray(sp["total"]) / np.log(eg[1:] / eg[:-1])
    lo = 5531.0                                     # lower edge of the ANL fast group, eV
    keep = [(max(lo, e), v) for e, v, hi in zip(eg[:-1], u / u.max(), eg[1:]) if hi > lo and v > 0.05 or e > 5e6]
    write_csv("diagrams/data/ch24-cuts.csv", ["E_MeV", "rel"],
              [[round(float(e) / 1e6, 6), round(float(v), 5)] for e, v in keep])
    # what the Al-27(n,alpha) foil sees of it: reactions per unit lethargy, same normalisation
    rx = np.array(endf()["Al-27"]["mt107_b"]) * np.asarray(sp["total"]) / np.log(eg[1:] / eg[:-1])
    write_csv("diagrams/data/ch24-monitor.csv", ["E_MeV", "flux", "react"],
              [[round(float(e) / 1e6, 5), round(float(v), 5), round(float(w), 5)]
               for e, v, w in zip(eg[:-1], u / u.max(), rx / rx.max()) if e > 2e4])


if __name__ == "__main__":
    _, out = lessons_e.griess_hrr()
    plate(out).save("companion/ch24/expected/l_plate.txt")
    kim(out).save("companion/ch24/expected/l_kim.txt")
    figure_data(out)
