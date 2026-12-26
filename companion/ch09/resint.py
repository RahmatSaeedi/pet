"""Chapter 9 lesson f: effective resonance integral of U-238 in a homogeneous
mixture, I(sigma_b), from the ENDF/B-VIII.0 resolved resonances below 1 keV
(Chapter 6 data), Doppler-broadened single-level shapes, NR and WR
approximations, plus the 1/v capture tail above the thermal cut-off
(0.625 eV, Chapter 8's A-142 and the bottom of ANL group 2). Also: the
table read at the cell values of the chapter, the step-by-step
reconciliation with Chapter 8's pointwise table (ieff_curve), and the line
shape of the 6.67 eV resonance at three temperatures (figure data)."""
from __future__ import annotations

import math

import numpy as np

from common import data, model, reg, sigma_pot_u, u238_table, xs
from homayoun.chapters import load
from homayoun.report import Report, write_csv

SIGMA_B = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 1.0e4, 3.0e4, 1.0e5]
CH8_ROWS = [10.0, 100.0, 1000.0, 1.0e12]          # rows of Ch 8's ieff_curve


def cut_off() -> float:
    return float(reg("slowing08.thermal_cutoff_eV"))


def i_nr(tab, sb):
    g = reg("ch09.res_grid")
    return model.i_res_homogeneous(tab, sb, sigma_pot_u(), int(g[0]), g[1], "NR")


# [start: solve]
def solve(t_k=None):
    t_k = t_k or reg("ch09.fuel_temp_K")
    tab = u238_table(t_k)
    g = reg("ch09.res_grid")
    sp = sigma_pot_u()
    tail = model.i_one_over_v(xs("U-238", "sigma_g"), cut_off())
    dil = model.i_res_homogeneous(tab, 1.0e12, sp, int(g[0]), g[1])
    rows = []
    for sb in SIGMA_B:
        nr = model.i_res_homogeneous(tab, sb, sp, int(g[0]), g[1], "NR")
        wr = model.i_res_homogeneous(tab, sb, sp, int(g[0]), g[1], "WR")
        rows.append((sb, nr + tail, wr + tail))
    first = [(e0, model.i_res_homogeneous([(e0, s0, gm, gg, x)], 1e12, sp,
                                          int(g[0]), g[1]))
             for e0, s0, gm, gg, x in tab[:5]]
    return t_k, len(tab), sp, dil, tail, rows, first, tab[0]
# [end: solve]


def at_cell_values(t_k, tail, rows):
    """I_NR at the sigma_b values the chapter uses: read from the table
    (linear and log-log in sigma_b between rows) and computed directly."""
    from common import bell_fit, meat_anl, sigma_b_equivalence, tau_moderator
    meat = meat_anl("leu")
    c = model.dancoff_slab(tau_moderator(meat))
    cases = [("HEU lattice, a = 1", sigma_b_equivalence(meat_anl("heu"), c, 1.0)),
             ("MEU lattice, a = 1", sigma_b_equivalence(meat_anl("meu"), c, 1.0)),
             ("LEU lattice, a = 1", sigma_b_equivalence(meat, c, 1.0)),
             ("LEU lattice, a fitted", sigma_b_equivalence(meat, c, bell_fit())),
             ("isolated LEU plate", sigma_b_equivalence(meat, 0.0, 1.0))]
    sbs = [x[0] for x in rows]
    nrs = [x[1] for x in rows]
    tab = u238_table(t_k)
    lnlog = [math.exp(model.interp_log(sb, sbs, np.log(nrs))) for _, sb in cases]
    return [(name, sb, model.interp_log(sb, sbs, nrs), ll, i_nr(tab, sb) + tail)
            for (name, sb), ll in zip(cases, lnlog)]


def ch8_reconcile(t9, tail):
    """Chapter 8's pointwise NR integral (ieff_curve.py: 0.625 eV - 1 keV,
    real 1/E weight, sqrt(Er/E) on capture, interference term, 293.6 K)
    changed one convention at a time into this chapter's line-by-line form."""
    m8 = load(8, "model")
    t8 = float(reg("slowing08.temperature_K"))
    r = data.nuclear()["neutron_xs"]["resonances"]["U-238"]
    res = [(float(e), float(gn), float(gg)) for e, j, gn, gg in r["rows"]
           if 0 < float(e) < 1000.0]
    awr, rad = float(r["AWR"]), float(r["scattering_radius_fm"]) * 0.1
    e = np.logspace(math.log10(cut_off()), 3.0, 200000)
    sp = 4.0 * math.pi * rad * rad

    def xs_pw(t, interference=True, sqrt_e=True):
        cap = np.zeros_like(e)
        el = np.full_like(e, sp)
        for e0, gn, gg in res:
            gam = gn + gg
            s0 = m8.peak_sigma0(e0, gn, gg, awr)
            psi, chi = m8.psi_chi(2.0 * (e - e0) / gam,
                                  gam / m8.doppler_width(e0, awr, t))
            cap += s0 * gg / gam * (np.sqrt(e0 / e) if sqrt_e else 1.0) * psi
            el += s0 * gn / gam * psi
            if interference:
                el += s0 * 2.0 * rad / math.sqrt(m8.lambda_bar2(e0, awr)) * chi
        return cap, el

    steps = [xs_pw(t8), xs_pw(t9), xs_pw(t9, False), xs_pw(t9, False, False)]
    tab = u238_table(t9)
    out = []
    for sd in CH8_ROWS:
        v = [m8.ri_numeric(e, cap, el, sp, sd, "NR") for cap, el in steps]
        v.append(i_nr(tab, sd))
        v.append(v[-1] + tail)
        out.append([sd] + v)
    return t8, out


def line_shape():
    """sigma_gamma(E) of the 6.67 eV resonance at 0 K (natural), 293 K, 1000 K."""
    out = []
    e = np.linspace(6.2, 7.15, 191)
    cols = []
    for t in (1.0e-6, 293.15, 1000.0):
        e0, s0, gm, gg, xi_ = u238_table(t)[0]
        x = 2 * (e - e0) / gm
        cols.append(s0 * gg / gm * model.psi(x, xi_ if t > 1 else 1e9))
    for i, ee in enumerate(e):
        out.append([ee] + [c[i] for c in cols])
    return out


def main():
    t_k, n, sp, dil, tail, rows, first, r0 = solve()
    r = Report()
    r.kv("fuel temperature", t_k, ".2f", "K")
    r.kv("resolved s-wave resonances used", n, "d")
    r.kv("U-238 potential scattering 4 pi a^2", sp, ".2f", "b")
    r.kv("dilute I, resonances only", dil, ".2f", "b")
    r.kv(f"1/v capture tail above {cut_off():g} eV", tail, ".3f", "b")
    r.kv("dilute I (resonances + tail)", dil + tail, ".2f", "b")
    atlas = data.nuclear()["neutron_xs"]["nuclides"]["U-238"]["I_g"]["value"]
    tail05 = model.i_one_over_v(xs("U-238", "sigma_g"), 0.5) - tail
    r.kv("Atlas 2006 dilute I_gamma (from 0.5 eV)", atlas, ".0f", "b")
    r.kv("  1/v part between 0.5 and 0.625 eV", tail05, ".3f", "b")
    r.kv("  missing above 1 keV (Atlas - ours)", atlas - tail05 - dil - tail,
         ".2f", "b")
    r.line()
    r.line("Largest dilute contributions; share of the resonance-only sum")
    r.table(["E0 eV", "I_i b", "share"], [[e, i, i / dil] for e, i in first],
            [".3f", ".2f", ".3f"])
    e0, s0, gm, gg, xi_ = r0
    r.kv("6.67 eV: peak sigma0", s0, ".0f", "b")
    r.kv("6.67 eV: Gamma / Doppler width", xi_, ".4f")
    r.line()
    r.line("Effective resonance integral I(sigma_d), barns, tail included")
    r.table(["sigma_d b", "I NR", "I WR"], [list(x) for x in rows],
            [".0f", ".2f", ".2f"])
    r.save("companion/ch09/expected/resint.txt")

    cells = at_cell_values(t_k, tail, rows)
    r = Report()
    r.line("I NR at the cell values: read from the table above, and direct")
    r.line("(lin: I linear in ln sigma_d; log: ln I linear in ln sigma_d)")
    r.table(["case", "sigma_d b", "lin b", "log b", "direct b"],
            [list(x) for x in cells], ["s", ".1f", ".2f", ".2f", ".2f"])
    r.save("companion/ch09/expected/resint_cells.txt")
    t8, rec = ch8_reconcile(t_k, tail)
    r = Report()
    r.line(f"Chapter 8 table (NR, {t8:g} K) -> this table, one change per column")
    r.line("A Ch 8 | B T = 293.15 K | C no interference | D no sqrt(Er/E) |")
    r.line("E this chapter's lines (1/E = 1/Er, +-60 Gamma + closed wings) |")
    r.line("F E + 1/v tail above 0.625 eV")
    r.table(["sigma_d", "A", "B", "C", "D", "E", "F"],
            [["dilute" if x[0] > 1e9 else f"{x[0]:g}"] + x[1:] for x in rec],
            ["s", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.save("companion/ch09/expected/resint_ch8.txt")
    write_csv("diagrams/data/ch09-resint.csv", ["sb", "nr", "wr"],
              [list(x) for x in rows])
    write_csv("diagrams/data/ch09-resonance.csv", ["E", "t0", "t293", "t1000"],
              line_shape())


if __name__ == "__main__":
    main()
