"""Lesson b-channels: partial cross sections at 2200 m/s (0.0253 eV) of the
HRR materials, the absorption share of a collision, and the lab threshold
of inelastic scattering to an illustrative level (A-111)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report

NUC = ["H-1", "B-10", "O-16", "Al-27", "Au-197", "U-235", "U-238"]


def part(n: str, q: str) -> float:
    return inp.xs(n, q) if inp.has(n, q) else 0.0


# [start: solve]
def solve():
    rows = []
    for n in NUC:
        s_s, s_g, s_f = part(n, "sigma_s_free"), part(n, "sigma_g"), part(n, "sigma_f")
        s_a = max(inp.xs(n, "sigma_a"), s_g + s_f)  # Sears, or ENDF8 sum (U)
        other = max(0.0, s_a - s_g - s_f)          # (n,alpha), (n,p), ...
        s_t = s_s + s_a
        rows.append((n, s_s, s_g, s_f, other, s_t, s_a / s_t))
    e1 = inp.reg("teach06.inelastic_level_MeV")
    thr = [(n, inp.awr_of(n), m.inelastic_threshold(e1, inp.awr_of(n)))
           for n in ("O-16", "Al-27", "U-238")]
    return rows, e1, thr
# [end: solve]


def main():
    rows, e1, thr = solve()
    r = Report()
    r.line("Partial cross sections at 0.0253 eV (b): elastic (free atom),")
    r.line("capture, fission, other absorption = sigma_a(Sears) - capture - fission")
    r.line()
    r.table(["nuclide", "elastic", "capture", "fission", "other abs", "total",
             "P(abs)"], [list(x) for x in rows],
            ["s", ".4g", ".4g", ".4g", ".4g", ".4g", ".4f"])
    r.line("P(abs) = sigma_a / sigma_t, the chance that a collision absorbs;")
    r.line("U-235: sigma_a = capture + fission of ENDF/B-VIII.0 (Sears: 680.9 b)")
    r.line()
    r.line(f"Inelastic threshold to a level at {e1:g} MeV (illustrative): E1 (A+1)/A")
    r.table(["nuclide", "A", "threshold MeV"], [list(x) for x in thr],
            ["s", ".3f", ".4f"])
    r.save("companion/ch06/expected/lesson_channels.txt")


if __name__ == "__main__":
    main()
