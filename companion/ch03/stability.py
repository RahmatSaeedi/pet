"""Lessons of section b (nuclear stability): binding energy per nucleon
from AME2020 against the semi-empirical mass formula, isobar parabolas,
the most stable Z of a chain, and a strip of the chart of nuclides
around A = 64 classified from the masses alone.

Outputs: expected/stability_binding.txt, expected/stability_isobars.txt,
expected/stability_chart.txt; diagrams/data/ch03-binding.csv,
ch03-isobars-64.csv, ch03-isobars-89.csv, ch03-chart.csv.
"""
from __future__ import annotations

import math

import common
from common import data, model, Report, write_csv

SEMF = model.semf_from_register()
SHOW = ["H-2", "He-4", "C-12", "O-16", "O-18", "F-18", "Fe-56", "Ni-62",
        "Ni-64", "Cu-64", "Zr-89", "Mo-99", "I-131", "Lu-177", "U-235"]


# [start: binding]
def b_per_a(name: str) -> tuple[float, float]:
    """(B/A from AME2020, B/A from the SEMF) in MeV per nucleon."""
    z, a = model.za(name)
    b_ame = model.binding_energy(z, a, model.delta(name))
    return b_ame / a, SEMF.b(z, a) / a


def most_bound_per_a() -> list[tuple[int, str]]:
    """For every A in the data, the isobar with the largest B/A."""
    best: dict[int, tuple[float, str]] = {}
    for name in data.nuclear()["mass_excess"]:
        if name in ("n", "Tc-99m"):
            continue
        z, a = model.za(name)
        if a < 2:
            continue
        ba = b_per_a(name)[0]
        if a not in best or ba > best[a][0]:
            best[a] = (ba, name)
    return [(a, best[a][1]) for a in sorted(best)]
# [end: binding]


# [start: isobars]
def isobar_chain(a: int) -> list[tuple[int, str, float, float]]:
    """(Z, name, Delta_AME, Delta_SEMF) in MeV for the known isobars."""
    me = data.nuclear()["mass_excess"]
    out = []
    for z in range(1, 100):
        name = model.name_of(z, a)
        if name not in me:
            continue
        d_semf = (z * model.delta("H-1") + (a - z) * model.delta("n")
                  - SEMF.b(z, a))
        out.append((z, name, model.delta(name), d_semf))
    return out
# [end: isobars]


def binding_report() -> None:
    r = Report()
    r.line("Binding energy per nucleon: AME2020 masses vs the SEMF")
    r.line("(Krane constants: av 15.5, as 16.8, ac 0.72, asym 23, ap 34 MeV)")
    r.line()
    rows = []
    for n in SHOW:
        ame, semf = b_per_a(n)
        rows.append([n, ame * 1000, semf * 1000, (semf - ame) * 1000])
    r.table(["nuclide", "B/A AME keV", "B/A SEMF keV", "SEMF-AME keV"],
            rows, ["s", ".1f", ".1f", "+.1f"])
    curve = most_bound_per_a()
    pts = [(a, *b_per_a(n)) for a, n in curve]
    top = max(pts, key=lambda p: p[1])
    top_name = dict(curve)[top[0]]
    r.line()
    r.kv("mass numbers in the curve", len(curve), "d")
    r.kv("most bound per nucleon", f"{top_name} {top[1] * 1000:.1f} keV")
    heavy = [p for p in pts if p[0] >= 20]
    rms = math.sqrt(sum((p[2] - p[1]) ** 2 for p in heavy) / len(heavy))
    worst = max(heavy, key=lambda p: abs(p[2] - p[1]))
    r.kv("rms SEMF-AME, A >= 20", rms * 1000, ".0f", "keV/nucleon")
    r.kv("largest |SEMF-AME|, A >= 20",
         f"A={worst[0]} {(worst[2] - worst[1]) * 1000:+.0f} keV/nucleon")
    light = [p for p in pts if p[0] < 20]
    worst_l = max(light, key=lambda p: abs(p[2] - p[1]))
    r.kv("largest |SEMF-AME|, A < 20",
         f"A={worst_l[0]} {(worst_l[2] - worst_l[1]) * 1000:+.0f} keV/nucleon")
    r.save("companion/ch03/expected/stability_binding.txt")
    write_csv("diagrams/data/ch03-binding.csv", ["A", "ame", "semf"],
              [[a, b * 1000, s * 1000] for a, b, s in pts if a >= 4])


def isobar_report() -> None:
    r = Report()
    for a in (64, 89):
        chain = isobar_chain(a)
        dmin = min(c[2] for c in chain)
        smin = min(c[3] for c in chain)
        r.line(f"Isobar chain A = {a} (mass excess relative to the minimum)")
        rows = []
        for z, name, d, s in chain:
            if abs(d - dmin) > 25.0:
                continue
            side = model.beta_side(z, a)
            rows.append([name, z, d - dmin, s - smin, side])
        r.table(["nuclide", "Z", "AME MeV", "SEMF MeV", "single-beta side"],
                rows, ["s", "d", ".3f", ".3f", "s"])
        write_csv(f"diagrams/data/ch03-isobars-{a}.csv",
                  ["Z", "ame", "semf"], [[x[1], x[2], x[3]] for x in rows])
        r.line()
    r.line("Most stable Z of a chain: SEMF Z_min formula vs AME2020 minimum")
    rows = []
    for a in (11, 18, 64, 68, 89, 99, 131, 177):
        chain = isobar_chain(a)
        zbest = min(chain, key=lambda c: c[2])
        rows.append([a, SEMF.z_min(a), zbest[0], zbest[1],
                     SEMF.z_min(a) / a])
    r.table(["A", "Zmin SEMF", "Z AME", "lowest mass", "Zmin/A"],
            rows, ["d", ".2f", "d", "s", ".3f"])
    r.save("companion/ch03/expected/stability_isobars.txt")


# [start: chart]
def chart_strip(z_lo=25, z_hi=33, a_lo=52, a_hi=72):
    """Every nuclide of the strip with its single-beta side."""
    me = data.nuclear()["mass_excess"]
    cells = []
    for z in range(z_lo, z_hi + 1):
        for a in range(a_lo, a_hi + 1):
            if model.name_of(z, a) in me:
                cells.append((z, a - z, a, model.beta_side(z, a)))
    return cells
# [end: chart]


def chart_report() -> None:
    cells = chart_strip()
    code = {"stable": 0, "beta-": 1, "EC/beta+": 2, "both": 3}
    write_csv("diagrams/data/ch03-chart.csv", ["Z", "N", "A", "side"],
              [[z, n, a, code[s]] for z, n, a, s in cells])
    r = Report()
    r.line("Chart strip Z = 25..33, A = 52..72 classified from AME2020")
    r.line("(the edge nuclides lack a measured neighbour mass)")
    r.line()
    count = {k: sum(1 for c in cells if c[3] == k) for k in code}
    for k, v in count.items():
        r.kv(f"nuclides on side '{k}'", v, "d")
    r.line()
    r.line("Stable by the single-beta test (Z, N, A):")
    st = [f"{model.name_of(z, a)}" for z, n, a, s in cells if s == "stable"]
    for i in range(0, len(st), 8):
        r.line("  " + "  ".join(st[i:i + 8]))
    r.line("Odd-odd nuclides that can decay both ways:")
    both = [model.name_of(z, a) for z, n, a, s in cells if s == "both"]
    r.line("  " + "  ".join(both))
    r.save("companion/ch03/expected/stability_chart.txt")


def main() -> None:
    binding_report()
    isobar_report()
    chart_report()


if __name__ == "__main__":
    main()
