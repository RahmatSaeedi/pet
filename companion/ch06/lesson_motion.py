"""Lesson d-motion: thermal motion of the target atoms. Monte Carlo of the
relative energy seen by a 6.674 eV neutron on U-238 atoms of a gas at
293.6 K and 600 K (A-112 samples), against the first-order spread
sqrt(2 E kT/A) and the Doppler width Delta = sqrt(4 E kT/A)."""
from __future__ import annotations

import math

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def solve():
    r = inp.resonances("U-238")
    e_r = next(x for x in r["rows"] if x[0] > 0)[0]
    n = int(inp.reg("teach06.lesson_mc_samples"))
    seed = int(inp.reg("teach06.lesson_mc_seed"))
    out = []
    for t in (293.6, 600.0):
        d = m.doppler_mc(e_r, t, r["awr"], n, seed)
        v_atom = m.C_MS * math.sqrt(m.kt(t) / (r["awr"] * m.MN_EV))
        out.append(dict(t=t, sd=d["sd"], sd_f=d["sd_formula"], delta=d["delta"],
                        shift=d["mean"] - e_r, v_atom=v_atom, v_n=m.speed(e_r)))
    return e_r, out
# [end: solve]


def main():
    e_r, out = solve()
    r = Report()
    r.line(f"U-238 gas, neutron at {e_r:.4f} eV: spread of the relative energy")
    r.line()
    r.table(["T K", "v_n m/s", "sd V_x m/s", "sd MC meV", "sqrt(2EkT/A)",
             "Delta meV"],
            [[x["t"], x["v_n"], x["v_atom"], 1e3 * x["sd"], 1e3 * x["sd_f"],
              1e3 * x["delta"]] for x in out],
            [".1f", ".1f", ".1f", ".3f", ".3f", ".3f"])
    r.line("sd V_x = sqrt(kT/M), spread of the atom velocity along the path;")
    r.line("sqrt(2EkT/A) in meV; Delta = sqrt(2) x that spread")
    r.save("companion/ch06/expected/lesson_motion.txt")


if __name__ == "__main__":
    main()
