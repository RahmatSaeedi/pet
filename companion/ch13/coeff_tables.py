"""Lesson 13-b: the published ANL isothermal feedback tables of the LEU core.

Checks each tabulated drho against its two k values, computes the slopes on
several temperature ranges (the coefficient depends on the range), fits the
Doppler sqrt(T) law and writes the curves for figure ch13-coeffs.
"""
from __future__ import annotations

import numpy as np

from common import data, dollar, model
from homayoun.report import Report, write_csv

KEYS = {"water T": "anl_water_temp_leu", "density": "anl_water_density_leu",
        "Doppler": "anl_fuel_temp_leu"}


def table(name):
    d = data.reg("hrr_safety13." + KEYS[name])
    T = np.array(d["T_C"], float)
    k = np.array(d["keff"], float)
    r = np.array(d["drho_1000"], float) * 1e-3
    if name == "density":            # the void rows (0.90, 0.80) carry T = 100
        T, k, r = T[:6], k[:6], r[:6]
    return T, k, r


# [start: solve]
def solve():
    out = {}
    for name in KEYS:
        T, k, r = table(name)
        i38 = int(np.where(T == 38)[0][0])
        check = [model.drho_from_k(k[i38], kj) for kj in k]
        err = max(abs(c - x) for c, x in zip(check, r))
        sl = {hi: (np.interp(hi, T, r) - 0.0) / (hi - 38.0)
              for hi in (50.0, 75.0, 100.0, 200.0) if hi <= T.max()}
        out[name] = dict(T=T, r=r, err=err, slopes=sl)
    a, b = model.sqrtT_fit(*table("Doppler")[::2])
    T, _, r = table("Doppler")
    fit_res = r - (a + b * np.sqrt(T + 273.15))
    return out, (a, b, float(np.abs(fit_res).max()))
# [end: solve]


def main():
    out, (a, b, res) = solve()
    D = dollar()
    rep = Report()
    rep.line("ANL LEU tables, drho relative to 38 C (TECDOC-643 G-1 Tables 4-6)")
    rep.line()
    rep.table(["effect", "max |drho - (1/k38 - 1/k)|"],
              [[n, out[n]["err"]] for n in KEYS], ["", ".2e"])
    rep.line()
    rep.line("Mean coefficient from 38 C to T_hi, pcm/C (1 pcm = 1e-5)")
    rows = []
    for hi in (50.0, 75.0, 100.0, 200.0):
        row = [f"38 -> {hi:.0f} C"]
        for n in KEYS:
            s = out[n]["slopes"].get(hi)
            row.append(s * 1e5 if s is not None else "-")
        rows.append(row)
    rep.table(["range", "water T", "density", "Doppler"], rows,
              ["", ".3f", ".3f", ".3f"])
    s50 = sum(out[n]["slopes"][50.0] for n in KEYS)
    s100 = sum(out[n]["slopes"][100.0] for n in KEYS)
    rep.line()
    rep.kv("isothermal sum 38->50 C", s50 * 1e5, ".3f", "pcm/C")
    rep.kv("  in dollars", s50 / D * 100, ".3f", "cents/C")
    rep.kv("isothermal sum 38->100 C", s100 * 1e5, ".3f", "pcm/C")
    rep.kv("ratio (38->100)/(38->50)", s100 / s50, ".3f")
    rep.line()
    rep.line("Doppler law drho = a + b sqrt(T_K), fitted to Table 6")
    rep.kv("b", b * 1e5, ".3f", "pcm/sqrt(K)")
    rep.kv("largest residual", res * 1e5, ".3f", "pcm")
    rep.kv("local slope at 38 C, b/(2 sqrt T)", b / (2 * np.sqrt(311.15)) * 1e5,
           ".4f", "pcm/C")
    rep.kv("local slope at 200 C", b / (2 * np.sqrt(473.15)) * 1e5, ".4f", "pcm/C")
    rep.save("companion/ch13/expected/coeff_tables.txt")
    # figure: drho (pcm) vs T, three effects and their sum on a 20..100 C grid
    grid = np.arange(20.0, 100.1, 2.0)
    rows = []
    for t in grid:
        v = [np.interp(t, out[n]["T"], out[n]["r"]) * 1e5 for n in KEYS]
        rows.append([t, *v, sum(v)])
    write_csv("diagrams/data/ch13-coeffs.csv", ["T", "wt", "wd", "dop", "sum"], rows)


if __name__ == "__main__":
    main()
