"""Data of the figures added in the readability rewrite (v5).

Nothing new is modelled here: every curve comes from the functions that the
lessons already use. One CSV per figure, and the numbers that are typed into
schematic figures in expected/figures_v5.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
import l_coreworth as cw
import l_cycle
import l_numerics
import lib_cfh as L
import lib_de
from common import data, model
from homayoun.report import Report, write_csv

OUT = "diagrams/data/ch14-{}.csv"
PCM, H, DAY = lib_de.PCM, model.HOUR, model.DAY


def euler(r: Report) -> None:
    """Error of U-235 after 160 d against the step length (ppm)."""
    days = 160.0
    ref = l_numerics.run(0.25, days)[1][-1][0]
    rows = []
    for dt in (1, 2, 4, 8, 16):
        e = [abs(1e6 * (l_numerics.run(dt, days, k)[1][-1][0] / ref - 1))
             for k in (False, True)]
        rows.append([dt] + e)
    write_csv(OUT.format("euler"), ["dt", "plain", "corr"], rows)
    r.line("Step study, error of U-235 after 160 d")
    r.table(["dt d", "plain ppm", "corrected ppm"], rows, [".0f", ".1f", ".2f"])
    r.line()


def sm_flux(r: Report) -> None:
    """Samarium from zero at three fluxes, relative to equilibrium."""
    sm = lib_de.sm_inputs("bol")
    f0, phi = lib_de.core_fission_density(), sm["phi"]
    t = np.linspace(0, 60 * DAY, 241)
    cols = []
    for k in (0.5, 1.0, 4.0):
        seq = sm["sm"].equilibrium(k * f0, k * phi)[1]
        cols.append(sm["sm"].step(0.0, 0.0, k * f0, k * phi, t)[1] / seq)
    write_csv(OUT.format("sm-flux"), ["t", "half", "one", "four"],
              [[t[i] / DAY] + [x[i] for x in cols] for i in range(len(t))])
    r.line("Days to 90 % of the samarium equilibrium, flux x 0.5, 1, 4")
    r.line("  " + ", ".join(f"{lib_de.first_crossing(t, x, 0.9) / DAY:.1f}"
                            for x in cols))
    r.line()


def weekend(r: Report) -> None:
    """Worth of the xenon in the core after the Friday shutdown (pcm)."""
    w = cw.weekend()
    s = w["s"]
    eq = s["worth"] * PCM
    write_csv(OUT.format("weekend"), ["t", "xe"],
              [[t, eq * cw.xe_ratio(s, t)] for t in np.arange(0, 66.01, 0.25)])
    r.line("Weekend: xenon taken, and what the fuel offers without xenon (pcm)")
    offer = w["excess"] + eq
    rows = [[n, offer, eq * x, -ds, rho] for n, t, x, dx, ds, rho, k in w["rows"]]
    r.table(["moment", "offer", "xenon", "extra Sm", "left"], rows,
            ["", ".0f", ".0f", ".0f", ".0f"])
    r.kv("the same core at the start of the cycle offers",
         1e5 * model.rho(c.anl_keff("bol")) + eq, ".0f", "pcm")
    r.line()


def lrm(r: Report) -> None:
    """Distance of the published table from the fitted line, in reactivity."""
    f = L.kinf_fit()
    bs, ks = c.kinf_table()
    rows = [[b, PCM * (1 / (f["k0"] - f["a"] * b) - 1 / k)]
            for b, k in zip(bs, ks) if 5 <= b <= 50]
    write_csv(OUT.format("lrm"), ["B", "d"], rows)
    r.line("Table minus line, pcm")
    r.table(["B %", "pcm"], rows, [".0f", ".0f"])
    r.line()


def year(r: Report) -> None:
    """Standard elements per year against the discharge burnup."""
    g_year = 3110.0 * 1.1639
    rows = [[b, g_year / (b / 100 * c.u235_per_standard())]
            for b in np.arange(25, 70.1, 1.0)]
    write_csv(OUT.format("year"), ["B", "n"], rows)
    b1 = l_cycle.lrm_k_form()
    r.line("Elements per year at the burnup of 1, 3, 10 and many batches")
    b1 = b1["b1"] if isinstance(b1, dict) else b1
    pts = [[n, b, g_year / (b / 100 * c.u235_per_standard())]
           for n, b in [("1", b1), ("3", 1.5 * b1), ("10", 20 / 11 * b1),
                        ("many", 2 * b1), ("50 %", 50.0)]]
    r.table(["batches", "B %", "per year"], pts, ["", ".1f", ".1f"])


def main() -> None:
    r = Report()
    for fn in (euler, sm_flux, weekend, lrm, year):
        fn(r)
    r.save("companion/ch14/expected/figures_v5.txt")


if __name__ == "__main__":
    main()
