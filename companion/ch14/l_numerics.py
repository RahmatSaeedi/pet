"""Lesson sec-ch14-c-numerics: the depletion equations in matrix form,
the matrix exponential, the predictor-corrector step at constant power,
stiffness and the explicit-Euler limit; the element inventory to 60 %.

Settings: A-275 (time steps, Euler steps, burnups of the table); element
model A-261. Writes expected/l_numerics.txt and
diagrams/data/ch14-inventory.csv.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

import common as c
from common import data, model
import lib_cfh as L
from homayoun.report import Report, write_csv

DAY = model.DAY
HOUR = model.HOUR


def run(dt_d: float, days: float, corrector: bool = True):
    cd = c.chain_data()
    steps = int(round(days / dt_d))
    return model.deplete_constant_power(cd, c.anl_flux("bol"), c.element_n0(),
                                        c.element_fission_rate(), dt_d * DAY,
                                        steps, corrector=corrector)


def main():
    st = data.reg("ch14.numerics_study")
    cd = c.chain_data()
    shape = c.anl_flux("bol")
    n0 = np.append(np.array(c.element_n0()), 0.0)
    amp = c.element_fission_rate() / model.fission_rate(cd, shape, n0)
    a = model.burn_matrix(cd, [amp * p for p in shape])
    diag = -np.diag(a)[:-1]
    r = Report()
    r.line("Matrix form dN/dt = A N: diagonal loss rates (1/s), fresh flux")
    for k, v in zip(model.CHAIN, diag):
        r.kv(k, abs(v), ".4e", "1/s")
    nz = diag[diag > 0]
    r.kv("stiffness ratio max/min", nz.max() / nz.min(), ".3e")
    r.kv("explicit Euler bound 2/lambda_U239", 2 / cd.lam["U-239"] / 60, ".2f",
         "min")
    r.line()

    # explicit Euler on the constant-A system over euler_span_h
    span = st["euler_span_h"] * HOUR
    exact = expm(a * span) @ n0
    r.line(f"Explicit Euler over {st['euler_span_h']:.0f} h (constant flux):"
           " U-239 and Pu-239 / exact")
    rows = []
    for dtm in st["euler_dt_min"]:
        dt = dtm * 60.0
        n = model.explicit_euler_chain(a, n0, dt, int(round(span / dt)))
        g = 1.0 - cd.lam["U-239"] * dt - (diag[3] - cd.lam["U-239"]) * dt
        rows.append([dtm, g, n[3] / exact[3], n[5] / exact[5]])
    r.table(["dt min", "1-l29 dt", "U-239 ratio", "Pu-239 ratio"], rows,
            [".0f", ".4f", ".4e", ".4e"])
    r.line()

    # time-step study at constant power, 160 d
    days = 160.0
    ref = run(0.25, days)[1][-1]
    r.line(f"Step study at constant power, day {days:.0f}"
           " (reference dt 0.25 d with corrector)")
    rows = []
    for dt in st["dt_d"]:
        for corr in (True, False):
            n = run(dt, days, corr)[1][-1]
            rows.append([dt, "yes" if corr else "no",
                         100 * (1 - n[0] / n0[0]),
                         1e6 * (n[0] / ref[0] - 1), 1e4 * (n[5] / ref[5] - 1)])
    r.table(["dt d", "corr", "B %", "dN25 ppm", "dN49 1e-4"], rows,
            [".0f", "s", ".4f", ".2f", ".2f"])
    r.kv("reference B at day 160", 100 * (1 - ref[0] / n0[0]), ".4f", "%")
    r.line()

    # inventory table vs burnup (dt 1 d)
    ts, ns, amps = run(1.0, 520.0)
    bp = 100 * (1 - ns[:, 0] / ns[0, 0])
    r.line("Average element inventory (g) at constant power vs burnup")
    rows, csv = [], []
    split_rows = []
    for b in st["b_table_pct"]:
        i = int(np.searchsorted(bp, b))
        f = (b - bp[i - 1]) / (bp[i] - bp[i - 1])
        n = ns[i - 1] + f * (ns[i] - ns[i - 1])
        t = (ts[i - 1] + f * (ts[i] - ts[i - 1])) / DAY
        am = amps[i - 1]
        g = {k: L.grams(n[j], k) for j, k in enumerate(model.CHAIN)}
        rows.append([b, t, g["U-235"], g["U-236"], g["Pu-239"], g["Pu-240"],
                     g["Pu-241"], am / amps[0]])
        sp = model.fission_split(cd, shape, n[:-1])
        split_rows.append([b, sp.get("U-235", 0), sp.get("U-238", 0),
                           sp.get("Pu-239", 0), sp.get("Pu-241", 0)])
    r.table(["B %", "day", "U-235", "U-236", "Pu-239", "Pu-240", "Pu-241",
             "flux"], rows,
            [".0f", ".1f", ".1f", ".2f", ".2f", ".3f", ".3f", ".4f"])
    r.line("(flux = amplitude relative to the fresh element)")
    r.line()
    r.line("Share of fissions by nuclide")
    r.table(["B %", "U-235", "U-238", "Pu-239", "Pu-241"], split_rows,
            [".0f", ".4f", ".4f", ".4f", ".5f"])
    r.save("companion/ch14/expected/l_numerics.txt")
    for i in range(0, len(ts), 10):
        csv.append([ts[i] / DAY, bp[i], L.grams(ns[i, 0], "U-235"),
                    L.grams(ns[i, 5], "Pu-239"), L.grams(ns[i, 1], "U-236"),
                    L.grams(ns[i, 6], "Pu-240")])
    write_csv("diagrams/data/ch14-inventory.csv",
              ["day", "B", "u235", "pu239", "u236", "pu240"], csv)


if __name__ == "__main__":
    main()
