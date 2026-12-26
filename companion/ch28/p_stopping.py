"""Lessons f: Bethe stopping power, range, Bragg curve, straggling.
Output: expected/bethe.txt, expected/range.txt; CSV for the Bragg figure."""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, model as m, Report, write_csv


# [start: bethe]
def bethe_terms(t: float, material: str) -> dict:
    """The pieces of the Bethe formula for a proton of energy t (MeV)."""
    g = m.gamma(t)
    b2 = 1.0 - 1.0 / g ** 2
    i_mev = m.MATERIALS[material]["I"] * 1e-6
    pre = m.K_BETHE * m.MATERIALS[material]["Z_A"] / b2
    log = 0.5 * math.log(2 * m.ME * b2 * g ** 2 * m.tmax(t) / i_mev ** 2)
    return {"b2": b2, "prefactor": pre, "log": log,
            "S": pre * (log - b2)}
# [end: bethe]


def bethe() -> None:
    r = Report()
    r.line("Bethe formula, term by term: water (I = 78 eV)")
    rows = []
    for t in (1.0, 3.0, 10.0, 18.0, 100.0):
        d = bethe_terms(t, "water")
        rows.append([t, d["b2"], d["prefactor"], d["log"], d["S"]])
    r.table(["T MeV", "beta^2", "K Z/A/b2", "ln term", "S MeVcm2/g"], rows,
            [".0f", ".5f", ".2f", ".3f", ".2f"])
    r.line()
    r.line("Bethe against PSTAR (percent, Bethe base PSTAR)")
    for mat in ("water", "copper"):
        e, s, _ = m.pstar(mat)
        rows = []
        for t in (3.0, 5.0, 8.0, 12.0, 18.0):
            i = e.index(t)
            b = m.bethe(t, mat)
            rows.append([t, s[i], b, (b / s[i] - 1) * 100])
        r.line(mat)
        r.table(["T MeV", "PSTAR", "Bethe", "diff %"], rows,
                [".0f", ".2f", ".2f", "+.2f"])
    r.line()
    r.line("Metals with no PSTAR table: Bethe x ratio interpolated in Z")
    r.line("(neighbours Fe-Cu, Cu-Ge, Ge-Mo); 'Cu route' = first draft")
    rows = []
    for mat in ("nickel", "zinc", "yttrium"):
        rows.append([mat, m.bethe(12.0, mat), m.s_metal(mat)(12.0),
                     m.s_shell(mat)(12.0), m.bethe(9.0, mat),
                     m.s_metal(mat)(9.0), m.s_shell(mat)(9.0)])
    r.table(["target", "Bethe 12", "S 12", "Cu route 12", "Bethe 9", "S 9",
             "Cu route 9"], rows,
            [".5s", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line()
    r.line("Ratio PSTAR / Bethe of the elements with a table")
    rows, csv = [], []
    mats = ("water", "iron", "copper", "germanium", "molybdenum")
    for t in (3.0, 6.0, 10.0, 18.0):
        rows.append([t] + [m.shell_ratio(x, t) for x in mats])
    r.table(["T MeV", "water", "Fe", "Cu", "Ge", "Mo"], rows,
            [".0f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    for k in range(3, 21):
        t = float(k)
        csv.append([t] + [m.shell_ratio(x, t) for x in mats])
    write_csv("diagrams/data/ch28-shell.csv",
              ["T", "water", "Fe", "Cu", "Ge", "Mo"], csv)
    r.line("Leave one out (percent, base PSTAR of the element left out)")
    rows = []
    for t in (3.0, 6.0, 10.0, 18.0):
        cu = m.shell_ratio_z("copper", t, ("iron", "germanium")) / \
            m.shell_ratio("copper", t) - 1
        ge = m.shell_ratio_z("germanium", t, ("copper", "molybdenum")) / \
            m.shell_ratio("germanium", t) - 1
        rows.append([t, cu * 100, ge * 100])
    r.table(["T MeV", "Cu from Fe, Ge", "Ge from Cu, Mo"], rows,
            [".0f", "+.2f", "+.2f"])
    r.line()
    t = 18.0
    r.kv("T_max for 18 MeV proton", m.tmax(t) * 1e3, ".2f", "keV")
    r.kv("T_max / T", m.tmax(t) / t * 100, ".4f", "%")
    # logarithmic derivative d ln S / d ln T from the formula, water
    h = 1e-3
    for t in (3.0, 18.0):
        sl = (math.log(m.bethe(t * (1 + h), "water")) - math.log(
            m.bethe(t * (1 - h), "water"))) / (math.log(1 + h) - math.log(1 - h))
        r.kv(f"d ln S / d ln T at {t:.0f} MeV", sl, ".3f")
    r.save("companion/ch28/expected/bethe.txt")


def ranges() -> None:
    r = Report()
    r.line("CSDA range of protons: PSTAR table vs integral of 1/S")
    rows = []
    sw = m.s_of("water", "pstar")
    sb = m.s_of("water", "bethe")
    e, _, rng = m.pstar("water")
    for t in (3.0, 6.0, 10.0, 14.0, 18.0):
        rp = rng[e.index(t)]
        r1 = m.csda_range(t, sw)
        r2 = m.csda_range(t, sb)
        rows.append([t, rp, r1, r2, (r2 / rp - 1) * 100])
    r.table(["T MeV", "PSTAR R", "int PSTAR S", "int Bethe S", "diff %"],
            rows, [".0f", ".4f", ".4f", ".4f", "+.2f"])
    r.line()
    ec, _, rc = m.pstar("copper")
    r.kv("water, 18 MeV (PSTAR)", rng[e.index(18.0)], ".4f", "g/cm2")
    r.kv("water, 18 MeV in mm", rng[e.index(18.0)] * 10, ".2f", "mm")
    r.kv("copper, 18 MeV (PSTAR)", rc[ec.index(18.0)], ".4f", "g/cm2")
    r.kv("copper, 18 MeV in mm", rc[ec.index(18.0)] / common.RHO_CU * 10, ".3f",
         "mm")
    r.kv("range ratio water/copper (g/cm2)", rng[e.index(18.0)] /
         rc[ec.index(18.0)], ".3f")
    # scaling exponent R ~ T^p between 6 and 18 MeV
    p = math.log(rng[e.index(18.0)] / rng[e.index(6.0)]) / math.log(3.0)
    r.kv("range exponent p, R ~ T^p (6-18)", p, ".3f")
    r.line()
    sig = m.range_straggling(18.0, "water", sw)
    r.kv("sigma_R, water 18 MeV (Bohr)", sig, ".5f", "g/cm2")
    r.kv("sigma_R / R", sig / rng[e.index(18.0)] * 100, ".2f", "%")
    # Bragg curve: S against depth, layer by layer down to 0.02 MeV.  A
    # layer takes 1 % of the energy left, so the layers get thinner towards
    # the end.  S: PSTAR, 0.01-3 MeV rows of this chapter's overlay, then
    # Chapter 3's table.
    el, sl, rl = m.water_low()

    def slow(t: float) -> float:
        return m.interp(t, el, sl)

    one = []
    t, x = 18.0, 0.0
    while t > 0.02:
        s = slow(t)
        one.append([x, t, s])
        dt = 0.01 * t
        x += dt / slow(t - 0.5 * dt)
        t -= dt
    r_end = x + m.interp(t, el, rl)          # what is left: PSTAR range at t
    r.line()
    r.line("Bragg curve of ONE proton in water: layers that take 1 % of the")
    r.line("energy each, PSTAR S down to 0.02 MeV")
    sel = []
    for want in (18.0, 16.0, 14.0, 12.0, 10.0, 8.0, 6.0, 4.0, 2.0, 1.0, 0.5,
                 0.2, 0.08, 0.02):
        sel.append(min(one, key=lambda c: abs(c[1] - want)))
    r.table(["depth g/cm2", "T MeV", "S MeVcm2/g"], sel,
            [".4f", ".3f", ".1f"])
    k = max(range(len(sl)), key=lambda i: sl[i])
    r.kv("largest S of PSTAR water", sl[k], ".0f", "MeV cm2/g")
    r.kv("  at the energy", el[k], ".2f", "MeV")
    r.kv("  over the entry value 28.4", sl[k] / sw(18.0), ".1f")
    r.kv("  range left there", rl[k] * 1e4, ".1f", "um")
    r.kv("range left at 1 MeV", rl[el.index(1.0)] * 1e4, ".0f", "um")
    r.kv("sum of the layers + range left at the end", r_end, ".4f", "g/cm2")
    # a beam: every proton stops at its own depth, Gaussian with sigma_R; the
    # mean S at a depth is the one-proton curve averaged over the end depths
    rr = rng[e.index(18.0)]
    left = [r_end - c[0] for c in one]       # path left (g/cm2), falling

    def s_left(y: float) -> float:
        if y <= left[-1]:
            return one[-1][2] if y > 0 else 0.0
        for i in range(1, len(left)):
            if y >= left[i]:
                f = (left[i - 1] - y) / (left[i - 1] - left[i])
                return one[i - 1][2] + f * (one[i][2] - one[i - 1][2])
        return 0.0

    s_tab = [s_left(1e-5 * i) for i in range(0, 36000)]

    def s_beam(x: float) -> float:
        tot = wsum = 0.0
        for j in range(-800, 801):
            z = j * 0.005                    # -4 ... 4 sigma
            w = math.exp(-0.5 * z * z)
            y = rr + z * sig - x
            i = int(round(y / 1e-5))
            tot += w * (s_tab[min(i, 35999)] if i > 0 else 0.0)
            wsum += w
        return tot / wsum

    beam_rows = [[0.002 * i, s_beam(0.002 * i)] for i in range(0, 166)]
    beam_rows += [[0.330 + 0.0005 * i, s_beam(0.330 + 0.0005 * i)]
                  for i in range(4, 81)]
    pk = max(beam_rows, key=lambda c: c[1])
    r.line()
    r.line("The same curve averaged over a beam (end depths Gaussian, sigma_R)")
    r.kv("peak of the beam average", pk[1], ".0f", "MeV cm2/g")
    r.kv("  at depth", pk[0], ".3f", "g/cm2")
    r.kv("  over the entry value", pk[1] / sw(18.0), ".1f")
    write_csv("diagrams/data/ch28-bragg.csv", ["x_gcm2", "T_MeV", "S"],
              [[c[0], c[1], c[2]] for c in one])
    write_csv("diagrams/data/ch28-bragg-beam.csv", ["x_gcm2", "S"], beam_rows)
    # degrader: 25 um copper-like foil, energy and straggling
    sc = m.s_of("copper", "pstar")
    rho = common.RHO_CU
    x = 25e-4 * rho
    e_out = m.energy_after(18.0, x, sc)
    r.line()
    r.kv("25 um copper foil, mass thickness", x * 1e3, ".2f", "mg/cm2")
    r.kv("energy after foil", e_out, ".3f", "MeV")
    r.kv("energy lost", 18.0 - e_out, ".3f", "MeV")
    r.kv("Bohr sigma_E in the foil", m.bohr_sigma_e(x, "copper") * 1e3,
         ".2f", "keV")
    csv = []
    for i, t in enumerate(e):
        csv.append([t, rng[i] * 10, rc[ec.index(t)] / common.RHO_CU * 100])
    write_csv("diagrams/data/ch28-range.csv", ["T", "water_mm", "cu_10um"],
              csv)
    r.save("companion/ch28/expected/range.txt")



def table_rows() -> None:
    """PSTAR rows 1-20 MeV (the stored table), printed for the reader."""
    r = Report()
    r.line("PSTAR total stopping power and CSDA range, 1-20 MeV")
    e, sw_, rw = m.pstar("water")
    _, sc_, rc = m.pstar("copper")
    rows = [[e[i], sw_[i], sc_[i], rw[i], rc[i]] for i in range(len(e))]
    r.table(["T MeV", "S water", "S Cu", "R water", "R Cu"], rows,
            [".0f", ".2f", ".2f", ".5f", ".5f"])
    r.line("S in MeV cm2/g, R in g/cm2")
    r.save("companion/ch28/expected/pstar_rows.txt")

if __name__ == "__main__":
    bethe()
    ranges()
    table_rows()
