"""WE 6-12 (G): nuclear-data decision record for Part II: the spread between
evaluations for the quantities this chapter hands to later chapters."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report
import we7_westcott


# [start: solve]
def spread(vals):
    v = [x for x in vals if x == x]
    return 100 * (max(v) - min(v)) / min(v)


def solve():
    u = inp.nx()["nuclides"]["U-235"]
    rows = []
    sf, sg = inp.xs("U-235", "sigma_f"), inp.xs("U-235", "sigma_g")
    rows.append(("U-235 sigma_a", "B8 sum/Sears", sf + sg,
                 inp.xs("U-235", "sigma_a"), float("nan")))
    rows.append(("U-235 sigma_f", "B8/Std17/Atlas", sf,
                 float(u["sigma_f"]["std2017"]), float(u["sigma_f"]["atlas"])))
    rows.append(("U-235 nu", "B8/Std17/B7.1",
                 float(inp.u235()["nu_bar_thermal"]["value"]),
                 float(inp.u235()["nu_bar_thermal"]["std2017"]),
                 float(inp.u235()["nu_bar_thermal"]["endf71"])))
    pairs = [("Lu-176", "sigma_g", "Lu-176 sigma0"),
             ("Lu-176", "I_g", "Lu-176 I0"),
             ("Cd-113", "sigma_g", "Cd-113 sigma0"),
             ("Al-27", "I_g", "Al-27 I0"),
             ("Be-9", "sigma_g", "Be-9 sigma0"),
             ("O-16", "sigma_s_free", "O-16 sigma_s"),
             ("Zr-96", "sigma_s_free", "Zr-96 sigma_s")]
    for nuc, q, lab in pairs:
        e = inp.xs_entry(nuc, q)
        rows.append((lab, "Atlas/B7.1", float(e["value"]), float(e["endf71"]),
                     float("nan")))
    g = we7_westcott.g_of("Lu-176", 293.6)
    e = inp.xs_entry("Lu-176", "g_g")
    rows.append(("Lu-176 g", "Atlas/B7.1/B8 rb",
                 float(e["value"]), float(e["endf71"]), g))
    return [(a, b, c, d, f, spread([c, d, f])) for a, b, c, d, f in rows]
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Spread between evaluations (max - min) / min; B8 = ENDF/B-VIII.0,")
    r.line("B7.1 = ENDF/B-VII.1, Std17 = standards 2017, rb = rebuilt here")
    r.line()
    r.table(["quantity", "sources", "v1", "v2", "v3", "spread %"],
            [list(x) for x in rows], ["s", "s", ".5g", ".5g", ".5g", ".2f"])
    r.line()
    r.line("Lu-176 g sigma0 at 38 C; g of each source scaled with g(T) of the levels")
    fac = we7_westcott.g_of("Lu-176", 311.15) / we7_westcott.g_of("Lu-176", 293.6)
    s, g = inp.xs_entry("Lu-176", "sigma_g"), inp.xs_entry("Lu-176", "g_g")
    g38 = we7_westcott.g_of("Lu-176", 311.15)
    s_at, s_b7 = float(s["value"]), float(s["endf71"])
    g_at, g_b7 = float(g["value"]) * fac, float(g["endf71"]) * fac
    r.table(["pair", "sigma0 b", "g(38 C)", "g sigma0 b", "book/pair"],
            [["Atlas both", s_at, g_at, s_at * g_at, s_at * g38 / (s_at * g_at)],
             ["B7.1 both", s_b7, g_b7, s_b7 * g_b7, s_at * g38 / (s_b7 * g_b7)],
             ["book (mixed)", s_at, g38, s_at * g38, 1.0]],
            ["s", ".0f", ".3f", ".0f", ".4f"])
    r.kv("g spread, Atlas against B7.1", spread([float(g["value"]), float(g["endf71"])]),
         ".2f", "%")
    r.save("companion/ch06/expected/we12_data_record.txt")


if __name__ == "__main__":
    main()
