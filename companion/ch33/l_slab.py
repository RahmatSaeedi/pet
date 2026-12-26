"""Lesson d3 / WE 33-8: the wide beam behind a finite wall against the point
source in an infinite medium.  The finite-wall numbers come from the cached
runs of wall_runs.py (group slab, 1 MeV).  Then the slanting beam (group slant)
and lead against the plane-beam slab of NUREG/CR-5740 (group leadwall)."""
import math

import common as C
import wall_runs as W

X = [1, 2, 4, 7, 10]
MEDIA = ("concrete", "water", "iron", "lead")


# [start: solve]
def compare(medium="concrete", E=1.0):
    """(depth, B behind the wall, its standard error, B in the infinite medium).
    Where a longer run of the same wall exists (group leadwall) it is used."""
    d = {**W.load()["slab"], **W.load()["leadwall"]}
    case = C.load_case(medium, E)
    return [(x, d[f"{medium} {x}"]["B"], d[f"{medium} {x}"]["se_B"], float(C.b_at(case, x))) for x in X]
# [end: solve]


def slanting():
    """(medium, degrees, slant depth, B behind the wall, se, B infinite there)."""
    d, out = W.load()["slant"], []
    for med, deg in (("concrete", 45), ("concrete", 60), ("lead", 60)):
        v, x = d[f"{med} 4, {deg} deg"], 4.0 / math.cos(math.radians(deg))
        out.append((med, deg, x, v["B"], v["se_B"], float(C.b_at(C.load_case(med, 1.0), x))))
    return out


def lead_plane():
    """Lead, plane beam, 1 MeV: (depth, ours, se, published finite slab,
    published infinite medium, published surface of tissue behind the slab)."""
    p = C.m.xs_data()["nureg5740"]["lead_plane_1MeV"]
    d = W.load()["leadwall"]
    return [(x, d[f"lead {x}"]["B"], d[f"lead {x}"]["se_B"], p["finite"][i], p["infinite"][i], p["tissue"][i])
            for i, x in enumerate(p["mfp"])]


def three_kinds():
    """Concrete, 1 MeV, X = 4: count behind the wall, kerma behind the wall,
    kerma in the infinite medium."""
    v = W.load()["slab"]["concrete 4"]
    return 1 + v["number"] / v["uncollided"], v["B"], float(C.b_at(C.load_case("concrete", 1.0), 4))


def main():
    r = C.Report()
    r.line("Wide parallel beam on a wall (vacuum behind) against a point source")
    r.line("in an infinite medium: air-kerma buildup, same depth in mfp")
    rows = []
    for medium in MEDIA:
        for x, b, se, binf in compare(medium):
            rows.append([f"{medium} 1 MeV", x, b, se / b, binf, binf / b - 1.0])
    r.table(["case", "mfp", "B slab", "rel se", "B point", "point/slab-1"], rows,
            ["s", ".0f", ".3f", ".4f", ".3f", "+.1%"])
    r.line()
    r.line("Slanting parallel beam on a wall of 4 mfp, 1 MeV, B at the slant depth")
    r.table(["wall", "degrees", "slant depth", "B slab", "rel se", "B point", "point/slab"],
            [[a, b, c, d, e / d, f, f / d] for a, b, c, d, e, f in slanting()],
            ["s", "d", ".2f", ".2f", ".4f", ".2f", ".2f"])
    r.line()
    r.line("Lead, plane beam, 1 MeV, against NUREG/CR-5740 Table 3")
    r.table(["mfp", "ours", "rel se", "report, slab", "ours/report-1", "infinite", "tissue behind"],
            [[x, b, s / b, p, b / p - 1, q, t] for x, b, s, p, q, t in lead_plane()],
            ["d", ".3f", ".4f", ".2f", "+.1%", ".2f", ".2f"])
    r.line()
    a, b, c = three_kinds()
    r.line(f"Concrete, 1 MeV, X = 4: count behind the wall {a:.2f}, kerma there {b:.2f},")
    r.line(f"  kerma in the infinite medium {c:.2f}")
    r.save("companion/ch33/expected/l_slab.txt")


if __name__ == "__main__":
    main()
