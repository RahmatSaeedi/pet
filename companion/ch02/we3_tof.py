"""WE 2-3 (A): TOF effective-sensitivity (variance-reduction) gain for
published timing resolutions and three object diameters (eq-ch02-tof-gain,
eq-ch02-leff).
"""
from __future__ import annotations

import numpy as np

import inputs
import model
from inputs import data, C_LIGHT
from homayoun.report import Report, write_csv


def timings():
    old = data.reg("pet_physics.tof_trend_ps")[0]
    return [("older typical", old),
            ("Discovery MI 5-ring", inputs.published("dmi5")["tof_ps"]),
            ("Quadra (MRD 322)", inputs.published("quadra_mrd322")["tof_ps"]),
            ("Vision", inputs.published("vision")["tof_ps"]),
            ("Panorama GS", inputs.published("panorama")["tof_ps"])]


# [start: solve]
def solve():
    diam = [10.0 * x for x in data.reg("pet_protocol.object_diameters_cm")]
    f_tom = data.reg("pet_physics.tomitani_factor")
    rows = []
    for name, dt in timings():
        dx = model.tof_dx_mm(dt, C_LIGHT)
        g = [model.tof_gain(d, dx) for d in diam]
        rows.append((name, dt, dx, g))
    # Gaussian kernel: effective length / FWHM, closed form and numerical
    x = np.linspace(-200.0, 200.0, 400001)
    sig = 50.0 / model.FWHM_PER_SIGMA
    k = np.exp(-x * x / (2 * sig * sig))
    ratio_closed = model.gaussian_effective_length(50.0) / 50.0
    ratio_num = model.kernel_effective_length(x, k) / 50.0
    return diam, f_tom, rows, ratio_closed, ratio_num
# [end: solve]


def main():
    diam, f_tom, rows, rc, rn = solve()
    r = Report()
    r.line("dx = c dt / 2; gain G = D / dx (Budinger); SNR gain = sqrt(G)")
    r.line()
    hdr = ["scanner", "dt ps", "dx mm"] + [f"G D={d / 10:.0f}" for d in diam]
    r.table(hdr, [[n, dt, dx] + g for n, dt, dx, g in rows],
            ["s", ".0f", ".1f"] + [".1f"] * len(diam))
    r.line()
    d30 = diam[1]
    r.line(f"D = {d30 / 10:.0f} cm: three forms of the gain")
    r.table(["scanner", "D/dx", "D/1.6dx", "D/1.505dx", "sqrt(D/dx)"],
            [[n, d30 / dx, d30 / (f_tom * dx), d30 / (rc * dx), (d30 / dx) ** 0.5]
             for n, dt, dx, g in rows], ["s", ".1f", ".1f", ".1f", ".2f"])
    r.line()
    r.kv("dx for dt = 1 ns", model.tof_dx_mm(1000.0, C_LIGHT), ".1f", "mm")
    r.kv("Gaussian L_eff / FWHM, closed form", rc, ".4f")
    r.kv("Gaussian L_eff / FWHM, numerical", rn, ".4f")
    g_old, g_new = rows[0][3][1], rows[3][3][1]
    r.kv("Vision gain / older-typical gain", g_new / g_old, ".2f")
    r.kv("activity for equal noise, Vision", 1.0 / g_new, ".3f", "x non-TOF")
    g_tom = rows[3][3][1] / f_tom
    r.kv("same with the Tomitani form", 1.0 / g_tom, ".3f", "x non-TOF")
    r.save("companion/ch02/expected/we3_tof.txt")

    dts = np.linspace(100.0, 700.0, 61)
    write_csv("diagrams/data/ch02-tof.csv", ["dt", "g20", "g30", "g40"],
              [[t] + [model.tof_gain(d, model.tof_dx_mm(t, C_LIGHT)) for d in diam]
               for t in dts])
    write_csv("diagrams/data/ch02-tof-pts.csv", ["dt", "g30"],
              [[dt, g[1]] for _, dt, _, g in rows])


if __name__ == "__main__":
    main()
