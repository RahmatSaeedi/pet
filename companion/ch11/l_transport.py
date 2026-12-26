"""Chapter 11: the book's own Monte Carlo transport calculation of the same
core with FRESH fuel (research/ch11-montecarlo), read from its stored output
files. Nothing is calculated here except means of independent runs.

(a) Worth of a small object at the trap centre (P1), in the water beside the
    core (P4) and in the graphite (P3), in pcm with one standard deviation.
    An object is a cube: 3.5 cm3 inside 8 cm3 inside 10 cm3.
(b) Thermal flux (cubes of the same runs) and thermal importance (number of
    fission neutrons after twelve generations) at the three sites.
    Thermal flux averaged over the 3.5 cm3 cube with TeO2 and with water in it
    (P1, P4) or graphite (P3): the self-shielding that no cell model shows.
(c) k and the trap-centre to fuel ratio against the two-group model with
    fresh fuel: the part of the model error that is due to two groups and
    homogenised elements.
(d) The worths of (a) again in the two-group model with fresh fuel, so that
    only the method differs: the empty 10 cm3 and the Lu target at the three
    sites, and the trap water at -10 % density.
"""
from __future__ import annotations

import glob
import math
import os
import re
from dataclasses import replace

from common import PITCH_X, PITCH_Y, axial, cfe, eir_fuel, hrr_solution, model
from homayoun.report import ROOT, Report
from targets import positions, target
from we5_hrr_model import trap_ratios
from we8_displacement import capsule, trap_drop

FOLDER = os.path.join(ROOT, "research", "ch11-montecarlo")
OBJECTS = [("empty, 10 cm3", "v,v,v"), ("empty 8 cm3, Al wall 2 cm3", "v,v,al"),
           ("solid Al, 10 cm3", "al,al,al"), ("TeO2 20 g, 3.5 cm3", "te,-,-"),
           ("the same + empty + Al wall", "te,v,al"),
           ("Lu target in 3.5 cm3", "-+lu*0.000302,-,-")]


def files(stem: str) -> list[str]:
    out = sorted(glob.glob(os.path.join(FOLDER, f"results-{stem}-*.txt")))
    if not out:
        raise FileNotFoundError(stem)
    return out


def worths(path: str) -> dict:
    """{variant: (pcm, one standard deviation)}: the error of the variant and
    of the reference object together."""
    out, ref = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\s+VAR (\S+)\s+S=\S+\s+drho=([-+.\dE]+?)\+-([.\d]+) pcm", line)
        if m:
            v, e = float(m.group(2)), float(m.group(3))
            ref = e if ref is None else ref
            out[m.group(1)] = (v, math.hypot(e, ref))
    return out


def cube_flux(path: str) -> dict:
    """{variant: thermal flux averaged over the innermost cube (ins0)}."""
    out, key = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\s+VAR (\S+)", line)
        key = m.group(1) if m else key
        m = re.match(r"\s+ins0 .* flux th ([\d.E+-]+)", line)
        if m:
            out[key] = float(m.group(1))
    return out


# [start: solve]
def mean(runs: list[tuple]) -> tuple:
    """Weighted mean of independent runs and its standard deviation; the
    spread between the runs is used when it is larger than their errors."""
    w = [1 / e ** 2 for _, e in runs]
    m = sum(a * b for a, (b, _) in zip(w, runs)) / sum(w)
    internal = 1 / math.sqrt(sum(w))
    if len(runs) == 1:
        return m, internal
    spread = math.sqrt(sum(a * (b - m) ** 2 for a, (b, _) in zip(w, runs))
                       / (sum(w) * (len(runs) - 1)))
    return m, max(internal, spread)


def table() -> list:
    rows = []
    for name, spec in OBJECTS:
        row = [name]
        for site, base in (("P1", "w"), ("P4", "w"), ("P3", "g")):
            key = spec.replace("-", base)
            row.append(mean([worths(f)[key] for f in files(f"worth-{site}")]))
        rows.append(row)
    return rows
# [end: solve]


def site_runs() -> list[dict]:
    """Per run: k, thermal flux of the sites (per cm3), thermal and fast
    importance, track length of thermal neutrons in all 25 elements."""
    out = []
    for f in files("sites"):
        d = {"imp": {}, "flux": {}, "fuel": 0.0}
        for line in open(f, encoding="utf-8"):
            if " -> k = " in line:
                k, e = re.search(r"-> k = ([\d.]+) \+- ([\d.]+)", line).groups()
                d["k"] = (float(k), float(e))
            p = line.split()
            if line.startswith("  box "):
                d["flux"][p[1]] = float(p[6])
            elif line.startswith("  imp "):
                d["imp"][p[1], p[2]] = float(p[-1])
            elif len(p) > 3 and p[0] in ("meat", "clad", "water", "extra",
                                         "ctlside") and p[1] == "g3":
                d["fuel"] += float(p[3])
        out.append(d)
    return out


def centre_over_fuel(d: dict) -> float:
    """Thermal flux of the trap centre over the mean of the 25 elements, both
    averaged over the height. The box at P1 is 20 cm high: the chopped cosine
    converts it to the mean over 60 cm."""
    H, delta = axial()
    shape = model.axial_mean(H, delta) / model.axial_mean(20.0, delta + (H - 20.0) / 2)
    return d["flux"]["P1"] * shape / (d["fuel"] / (25 * PITCH_X * PITCH_Y * H))



def fresh_model() -> tuple:
    """Solution, centre/fuel and site values of the two-group model, fresh."""
    mesh = hrr_solution()["mesh"]
    mats = [eir_fuel(0.0) if m.name.startswith("fuel") else
            cfe(0.0) if m.name.startswith("cfe") else m for m in mesh.mats]
    q = model.solve(mesh.with_mats(mats=[replace(m) for m in mats]))
    v = {p: model.values_at(q, *xy) for p, xy in positions(mesh).items()}
    return q, trap_ratios(q)[0], v


def fresh_worths(q) -> dict:
    """pcm in the two-group model with fresh fuel: {(object, site): value}."""
    out = {("trap water", "P1"):
           model.pcm(model.perturb(q, trap_drop(q, 0.1))["exact"])}
    ax = model.axial_factor(*axial())
    for p, xy in positions(q["mesh"]).items():
        out["empty", p] = model.pcm(
            model.perturb(q, capsule(q, 10.0, p)[0])["exact"])
        out["Lu", p] = model.pcm(model.point_worth(q, xy, target("Lu")["s"], ax))
    return out


def main():
    r = Report()
    r.line("Monte Carlo transport, benchmark core, FRESH fuel, rods out")
    r.line("(a) worth of a small object, pcm +- one standard deviation")
    r.table(["object", "trap P1", "water P4", "graphite P3"],
            [[nm] + [f"{m:+.2f} +- {max(e, 0.01):.2f}" for m, e in v]
             for nm, *v in table()], ["s", "s", "s", "s"])
    lu = table()[-1]
    q = lu[2][0] / lu[3][0]
    r.kv("Lu target, P4 over P3", f"{q:.2f} +- "
         f"{q * math.hypot(lu[2][1] / lu[2][0], lu[3][1] / lu[3][0]):.2f}")
    for site, base in (("P1", "w"), ("P4", "w"), ("P3", "g")):
        v = [cube_flux(f) for f in files(f"worth-{site}")]
        v = [1 - c[f"te,{base},{base}"] / c[f"{base},{base},{base}"] for c in v]
        r.kv(f"TeO2 cube at {site}: fall of its own thermal flux",
             f"{100 * sum(v) / len(v):.0f}", "", "%", width=50)
    t = [worths(f)["w*0.9,w*0.9,w*0.9"] for f in files("trap-water")]
    m, e = mean(t)
    r.kv("all trap water at -10 % density", f"{m:.0f} +- {e:.0f}", "", "pcm")
    r.line()
    runs = site_runs()
    q2, c2, v = fresh_model()
    k2 = q2["k"]
    r.line("(b) site values; model = two groups, fresh fuel, same core")
    rows = []

    def flux(d):
        return d["flux"]["P4"] / d["flux"]["P3"]

    def imp(d):
        return d["imp"]["P4", "thermal"] / d["imp"]["P3", "thermal"]

    f2, i2 = v["P4"][0][1] / v["P3"][0][1], v["P4"][1][1] / v["P3"][1][1]
    for nm, f, mod in (
            ("thermal flux P4 / P3", flux, f2),
            ("thermal importance P4 / P3", imp, i2),
            ("their product", lambda d: flux(d) * imp(d), f2 * i2),
            ("thermal / fast importance, P1",
             lambda d: d["imp"]["P1", "thermal"] / d["imp"]["P1", "fast"],
             v["P1"][1][1] / v["P1"][1][0])):
        a = [f(d) for d in runs]
        rows.append([nm, " / ".join(f"{x:.3f}" for x in a), sum(a) / len(a), mod])
    r.table(["quantity", "each run", "transport", "model"], rows,
            ["s", "s", ".3f", ".3f"])
    r.line()
    r.line("(c) k and trap centre over fuel, thermal flux")
    k, ek = mean([d["k"] for d in runs])
    a = [centre_over_fuel(d) for d in runs]
    c = sum(a) / len(a)
    r.table(["quantity", "transport", "model", "model - transport"],
            [["k", f"{k:.4f} +- {ek:.4f}", f"{k2:.4f}", f"{k2 - k:+.4f}"],
             ["centre/fuel", f"{c:.2f} ({', '.join(f'{x:.2f}' for x in a)})", f"{c2:.2f}",
              f"{100 * (c2 / c - 1):+.0f} %"]], ["s", "s", "s", "s"])
    r.line()
    r.line("(d) worths with fresh fuel in both, pcm")
    two, tab = fresh_worths(q2), {nm: v for nm, *v in table()}
    rows = []
    for label, nm, key in (("empty, 10 cm3", "empty, 10 cm3", "empty"),
                           ("Lu target", "Lu target in 3.5 cm3", "Lu")):
        for site, (m, e) in zip(("P1", "P4", "P3"), tab[nm]):
            a = two[key, site]
            rows.append([label, site, f"{m:+.2f} +- {e:.2f}", f"{a:+.2f}",
                         f"{a / m:.2f} +- {abs(a / m * e / m):.2f}"])
    m, e = mean(t)
    a = two["trap water", "P1"]
    rows.append(["trap water -10 %", "trap", f"{m:+.0f} +- {e:.0f}", f"{a:+.0f}",
                 f"{a / m:.2f} +- {a / m * e / m:.2f}"])
    r.table(["object", "site", "transport", "two groups", "two groups / transport"],
            rows, ["s"] * 5)
    r.save("companion/ch11/expected/l_transport.txt")


if __name__ == "__main__":
    main()
