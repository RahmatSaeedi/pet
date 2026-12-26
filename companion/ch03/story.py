"""Chapter 3: numbers and figure data of the lessons that have no program of
their own (readability rewrite). Every number comes from the data files.

  sizes        nuclei drawn to scale, R = r0 A^(1/3)
  semf_terms   the five effects of the mass formula along the stable valley
  beta         allowed spectrum of the F-18 positron, with its mean energy
  doors        what can come out of p + O-18 (Q, product, stable or not)
  steps        thresholds of (p,n), (p,2n), (p,3n) and Rb-85(p,4n)
  penetration  WKB penetration against the beam energy, three targets
  track        an 18 MeV proton slowing down in water; where F-18 is born
  growth       F-18 in the target hour by hour; beam time of one batch
  purity       Cu-64 and Ga-68 purity against the clock
  half_lives   two evaluations of the same half-life, distance in sigmas
  carrier      Lu-177 and Cu-64 with their target atoms; zr88: Zr-88 share
  examples     extra numbers of the worked examples 2, 4, 5 and 9

Outputs: expected/story.txt and diagrams/data/ch03-*.csv
"""
from __future__ import annotations

import math
import random

import common
from common import R, Report, data, model, write_csv

BEAM = data.reg("cyclotron.energy")
T_F18 = data.half_life("F-18", "min")


def sizes(r: Report) -> None:
    r0 = data.reg("nuclear_models.r0_charge_fm")
    rng = random.Random(3)
    rows = []
    r.line("Radius R = r0 A^(1/3), r0 = %.1f fm" % r0)
    for k, (z, a) in enumerate([(8, 18), (28, 64), (71, 176)]):
        big = r0 * a ** (1 / 3)
        kinds = [1] * z + [0] * (a - z)
        rng.shuffle(kinds)
        for i, kind in enumerate(kinds, 1):
            rad = (big - 0.55) * math.sqrt((i - 0.5) / a)
            ang = math.radians(137.508 * i)
            rows.append([k, rad * math.cos(ang), rad * math.sin(ang), kind])
        r.line(f"Z = {z:2d}, A = {a:3d} .... R = {big:.2f} fm, "
               f"nucleons per fm3 = {a / (4 / 3 * math.pi * big ** 3):.4f}")
    write_csv("diagrams/data/ch03-sizes.csv", ["panel", "x", "y", "p"], rows)
    r.line()


def semf_terms() -> None:
    c = model.semf_from_register()
    rows = []
    for a in range(10, 251, 2):
        z = (a / 2) / (1 + c.ac / (4 * c.asym) * a ** (2 / 3))
        vol = c.av
        s = vol - c.as_ * a ** (-1 / 3)
        q = s - c.ac * z * (z - 1) * a ** (-4 / 3)
        t = q - c.asym * (a - 2 * z) ** 2 / a ** 2
        rows.append([a, vol, s, q, t])
    write_csv("diagrams/data/ch03-semf-terms.csv",
              ["A", "vol", "surf", "coul", "sym"], rows)


def beta(r: Report) -> None:
    """Number of positrons per keV: p E q^2 (ways of sharing the energy)
    times the pull or push of the nucleus on the slow ones (Fermi factor)."""
    me = 510.99895
    q = model.q_beta_plus("F-18", "O-18") * 1000
    alpha = data.constant("alpha")
    grid = [q * k / 400 for k in range(401)]

    def shape(t: float, fermi: bool) -> float:
        e, p = t + me, math.sqrt(t * (t + 2 * me))
        if p == 0:
            return 0.0
        f = 1.0
        if fermi:
            x = -2 * math.pi * 8 * alpha * e / p        # daughter O, Z = 8
            f = x / (1 - math.exp(-x))
        return f * p * e * (q - t) ** 2

    r.line("Allowed beta spectrum of F-18 (positron), end point %.1f keV" % q)
    cols = []
    for fermi in (False, True):
        y = [shape(t, fermi) for t in grid]
        area = sum(y) * (grid[1] - grid[0])
        mean = sum(t * v for t, v in zip(grid, y)) / sum(y)
        most = grid[y.index(max(y))]
        r.line(f"{'with' if fermi else 'without'} Fermi factor: mean "
               f"{mean:.1f} keV, most likely {most:.0f} keV, "
               f"mean/max {mean / q:.3f}")
        cols.append([v / area * 1000 for v in y])
    r.line("ENSDF mean positron energy ....... "
           f"{data.nuc('F-18')['beta_plus']['mean_keV']:.1f} keV")
    write_csv("diagrams/data/ch03-beta.csv", ["T", "free", "real"],
              [[t, a, b] for t, a, b in zip(grid, *cols)])
    r.line()


DOORS = [("O-18", ["g"], "F-19", "stable"), ("O-18", ["a"], "N-15", "stable"),
         ("O-18", ["n"], "F-18", "109.8 min"), ("O-18", ["t"], "O-16", "stable"),
         ("O-18", ["d"], "O-17", "stable"), ("O-18", ["n", "p"], "O-17", "stable"),
         ("O-16", ["a"], "N-13", "9.97 min")]


def doors(r: Report) -> None:
    r.line("What can come out of p + O-18 (and one door of O-16)")
    rows = []
    for t, ej, prod, state in DOORS:
        rx = R(t, "p", ej, prod)
        th = model.reaction_threshold(rx) if rx.q() < 0 else 0.0
        rows.append([f"{t}(p,{''.join(ej)}){prod}", rx.q(), th, state])
    r.table(["reaction", "Q MeV", "T_th MeV", "product"], rows,
            ["s", "+.3f", ".3f", "s"])
    r.line()
    lines = ["| واکنش | محصول | انرژی لازم پروتون ([MeV]{.ltr}) | محصول پرتوزاست؟ |",
             "|:--|:-:|--:|:--|"]
    for (name, q, th, state), (t, ej, prod, _) in zip(rows, DOORS):
        need = "هیچ" if q > 0 else f"${th:.1f}$"
        live = "نه" if state == "stable" else "**بله**"
        rmd = common.reaction_md(R(t, "p", ej, prod)).replace("n,p)", "np)")
        lines.append(f"| {rmd} | "
                     f"{common.nuc_md(prod)} | {need} | {live} |")
    lines.append("")
    lines.append(": کانال‌های مهم واکنش پروتون با آب هدف، تا هجده مگاالکترون‌ولت. "
                 "ستون سوم، یعنی انرژی آستانه، را دو درس آینده حساب می‌کنند "
                 "{#tbl-ch03-doors}")
    common.write_qmd("doors", "\n".join(lines))


def steps() -> None:
    rows = []
    for k, rx in enumerate([R("Ni-64", "p", ["n"], "Cu-64"),
                            R("Ni-64", "p", ["n"] * 2, "Cu-63"),
                            R("Ni-64", "p", ["n"] * 3, "Cu-62"),
                            R("Rb-85", "p", ["n"] * 4, "Sr-82")]):
        rows.append([k + 1, model.reaction_threshold(rx)])
    write_csv("diagrams/data/ch03-steps.csv", ["n", "th"], rows)


def penetration() -> None:
    r0 = data.reg("nuclear_models.r0_charge_fm")
    tg = [("O-18", 8, 18), ("Ni-64", 28, 64), ("Y-89", 39, 89)]
    rows = []
    for k in range(10, 121):
        e = k / 10
        row = [e]
        for name, z, a in tg:
            ma, mx = model.mass_mev("H-1"), model.mass_mev(name)
            row.append(model.wkb_penetration(
                1, z, model.e_cm(e, ma, mx), ma * mx / (ma + mx),
                model.coulomb_barrier(1, 1, z, a, r0)))
        rows.append(row)
    write_csv("diagrams/data/ch03-penetration.csv",
              ["E", "o18", "ni64", "y89"], rows)


def track(r: Report) -> None:
    """Depth against energy from dE/dx = -S, and F-18 made per 0.1 mm.
    Enriched water has the same electrons per cm3 as ordinary water, so the
    depth in mm holds for both (density 1 g/cm3 with the PSTAR table)."""
    es, ss = model.stopping("water")
    xs, ys = model.xs_recommended("O-18(p,n)F-18")
    rx = R("O-18", "p", ["n"], "F-18")
    xs, ys = model.with_threshold(xs, ys, model.reaction_threshold(rx))
    theta = data.reg("targets_ch03.o18_enrichment")
    n18 = 3.3428e22 * theta                    # O-18 nuclei per cm3
    de, e, x, made = 0.01, BEAM, 0.0, 0.0
    rows, marks, want = [], [], [14.0, 10.0, 5.0, 2.58]
    while e > 1.0 + de / 2:
        mid = e - de / 2
        dx = de / model.interp(mid, es, ss)
        sig = model.interp(mid, xs, ys) * 1e-27
        if round(e * 100) % 5 == 0:
            rows.append([x * 10, e, n18 * sig * 0.01 * 1e6])
        made += n18 * sig * dx
        x += dx
        e -= de
        while want and e <= want[0] + 1e-9:
            marks.append((want.pop(0), x * 10, made))
    r.line(f"An {BEAM:.0f} MeV proton in the enriched water of the target")
    r.line("(sigma: IAEA recommended table, TECDOC-1211)")
    for e1, d1, m1 in marks:
        r.line(f"slowed to {e1:5.2f} MeV at {d1:.2f} mm; F-18 so far "
               f"{m1 * 1e6:.0f} per million protons")
    rng = 0.3524 * 10
    rows.append([rng, 0.0, 0.0])
    r.line(f"stops at (PSTAR range) .......... {rng:.2f} mm")
    r.line(f"protons per F-18 ................ {1 / made:.0f}")
    r.line(f"beam energy per F-18 ............ {BEAM / made:.0f} MeV")
    write_csv("diagrams/data/ch03-track.csv", ["mm", "E", "rate"], rows)
    r.line()
    r.line("The same water with a beam that enters at a lower energy")
    mx, my = model.with_threshold(*model.xs_table("O-18(p,n)F-18"),
                                  model.reaction_threshold(rx))
    for name, (tx, ty) in (("IAEA recommended table", (xs, ys)),
                           ("TENDL-2019 (model)", (mx, my))):
        out = []
        for e_in in (5.0, 8.0, 11.0, 14.0, BEAM):
            part, e = 0.0, e_in
            while e > 2.0 + de / 2:
                mid = e - de / 2
                part += (n18 * model.interp(mid, tx, ty) * 1e-27
                         * de / model.interp(mid, es, ss))
                e -= de
            out.append([e_in, part * 1e6, part, part * 6.2415e12 / 1e9,
                        part * 6.2415e12 / 1e9 / e_in])
        out = [[a, b, c / out[-1][2], d, f] for a, b, c, d, f in out]
        r.line(name)
        r.table(["E_in MeV", "F-18/1e6 p", "share of 18", "GBq/uA",
                 "GBq per W"], out, [".0f", ".0f", ".3f", ".2f", ".3f"])
    r.line()
    r.line("A 5 MeV beam on the two metals, against the campus windows")
    r.line("(sigma: TENDL-2019; slope of S/rho: PSTAR copper, ratio only)")
    cs, cv = model.stopping("copper")
    for key, rx2, lo, hi in (
            ("Ni-64(p,n)Cu-64", R("Ni-64", "p", ["n"], "Cu-64"), 9.0, 12.0),
            ("Y-89(p,n)Zr-89", R("Y-89", "p", ["n"], "Zr-89"), 9.0, 14.0)):
        t0 = model.reaction_threshold(rx2)
        sx, sy = model.with_threshold(*model.xs_table(key), t0)
        small = model.yield_integral(sx, sy, cs, cv, t0, 5.0)
        big = model.yield_integral(sx, sy, cs, cv, lo, hi)
        r.line(f"{key}: 5 MeV to threshold / {hi:.0f} to {lo:.0f} MeV "
               f"= {100 * small / big:.1f} %")
    r.line()


def growth(r: Report) -> None:
    import yield_o18 as yo
    theta = data.reg("targets_ch03.o18_enrichment")
    ua = 1.0e-6 / yo.E_CHARGE / 1e9            # GBq per uA for one per proton
    y = yo.thick_yield(BEAM, 3.0, theta, model.xs_recommended) * ua
    y_mod = yo.thick_yield(BEAM, 3.0, theta) * ua
    guide = data.reg("cyclotron.f18_max_eob_GBq") / 2
    amp = 50.0
    sat = {"IAEA cross-section table": y * amp,
           "TENDL-2019 (model)": y_mod * amp,
           "measured target, low": 224 * 0.037 * amp,
           "measured target, high": 235 * 0.037 * amp,
           "IAEA guide, 166.5 GBq in 1 h": guide / (1 - 2 ** (-60 / T_F18))}
    r.line("F-18 in one target, 50 microampere")
    r.table(["beam h", "share", "added in this hour"],
            [[h, 1 - 2 ** (-60 * h / T_F18),
              2 ** (-60 * (h - 1) / T_F18) - 2 ** (-60 * h / T_F18)]
             for h in range(1, 9)], [".0f", ".3f", ".3f"])
    for k, s in sat.items():
        t = -T_F18 * math.log2(1 - 45.5 / s)
        r.line(f"{k}: ceiling {s:.0f} GBq = {s / amp:.1f} per uA;")
        r.line(f"    45.5 GBq takes {t:.1f} min")
    r.line("with the IAEA cross-section table, 50 uA, 45.5 GBq wanted")
    r.table(["beam h", "in target GBq", "last hour GBq"],
            [[h, y * amp * (1 - 2 ** (-60 * h / T_F18)),
              y * amp * (2 ** (-60 * (h - 1) / T_F18)
                         - 2 ** (-60 * h / T_F18))] for h in (1, 2, 4, 8)],
            [".0f", ".1f", ".1f"])
    r.table(["uA", "beam min", "charge uA h", "heat W"],
            [[i, t, i * t / 60, i * BEAM] for i, t in (
                (i, -T_F18 * math.log2(1 - 45.5 / (y * i)))
                for i in (50.0, 25.0, 17.5))],
            [".1f", ".1f", ".1f", ".0f"])
    one = 1 - 2 ** (-18 / T_F18)
    more = 1 - 2 ** (-78 / T_F18)
    r.line(f"18 min gives {one:.3f} of the ceiling; one hour more "
           f"{more:.3f}, {more / one:.1f} times as much")
    nat = data.abundance("O-18")
    r.line(f"natural water, O-18 fraction {nat:.5f}: ceiling "
           f"{y * amp * nat / 0.98:.2f} GBq, ratio {0.98 / nat:.0f}")
    for mci in (224, 235):
        r.line(f"measured target (2013) {mci} mCi/uA = {mci * 0.037:.2f} GBq/uA")
    write_csv("diagrams/data/ch03-growth18.csv", ["h", "share", "line"],
              [[k / 20, 1 - 2 ** (-3 * k / T_F18),
                math.log(2) / T_F18 * 3 * k] for k in range(0, 161)])
    write_csv("diagrams/data/ch03-hours.csv", ["h", "gain"],
              [[h, 2 ** (-60 * (h - 1) / T_F18) - 2 ** (-60 * h / T_F18)]
               for h in range(1, 9)])
    r.line()


def purity(r: Report) -> None:
    """Cu-64 among radioactive copper, and Ga-68 among radioactive gallium,
    enriched targets, after the end of bombardment."""
    cu = {"Cu-64": 1.0, "Cu-60": 6.084e-2, "Cu-61": 1.038e-3, "Cu-62": 1.644e-2}
    ga = {"Ga-68": 1.0, "Ga-67": 1.74e-3, "Ga-66": 7.61e-4}

    def pure(mix: dict, main: str, t: float) -> float:
        a = {k: v * 2 ** (-t / data.half_life(k, "h")) for k, v in mix.items()}
        return a[main] / sum(a.values())

    rows = [[k / 10, 100 * pure(cu, "Cu-64", k / 10),
             100 * pure(ga, "Ga-68", k / 10)] for k in range(0, 81)]
    write_csv("diagrams/data/ch03-purity.csv", ["h", "cu", "ga"], rows)
    r.line("Purity after the end of bombardment, percent")
    r.table(["h", "Cu-64", "Ga-68"], [x for x in rows if x[0] in
                                     (0, 1, 2, 3, 4, 6, 8)],
            [".0f", ".2f", ".2f"])
    r.line()


def carrier(r: Report) -> None:
    """Reactor products made in their own element: which share of the atoms
    of the element is the product, after t days at 1e14 n/cm2/s (teaching
    flux; capture in the product itself is left out)."""
    phi = 1.0e14
    r.line("Carrier: share of product atoms, 1e14 n/(cm2 s)")
    for name, sig, g, prod, days, parts in (
            ("Lu-176", 2020.0, 1.758, "Lu-177", 10.0,
             (data.abundance("Lu-176"), 0.8)),
            ("Cu-63", 4.5, 1.0, "Cu-64", 2.0, (data.abundance("Cu-63"),)),
            ("Mo-98", 0.13, 1.0, "Mo-99", 10.0, (data.abundance("Mo-98"),))):
        k = phi * g * sig * 1e-24
        lam = math.log(2) / data.half_life(prod, "s")
        t = days * 86400
        share = k / (lam - k) * (math.exp(-k * t) - math.exp(-lam * t))
        r.line(f"{name}: k = {k:.2e} /s; {days:.0f} d: target used "
               f"{1 - math.exp(-k * t):.2e}")
        r.line(f"    {prod} share {share:.2e} = 1 atom in {1 / share:.0f}"
               " (pure target isotope)")
        for th in parts:
            r.line(f"    target with {100 * th:.1f} % {name}: 1 atom in "
                   f"{1 / (th * share):.0f}")
    r.line(f"rate per atom, Lu-176 over Yb-176 (2.85 b) .. "
           f"{2020 * 1.758 / 2.85:.0f}")
    r.line()


def zr88(r: Report) -> None:
    """Zr-88 that comes with Zr-89 (window 14 -> 9 MeV) and its patience."""
    n88 = 46.0 / 3854.0                        # integrals, excitation.txt
    t88, t89 = data.half_life("Zr-88", "h"), \
        data.half_life("Zr-89", "h")
    a0 = n88 * t89 / t88
    r.line("Zr-88 in Zr-89, yttrium target 14 -> 9 MeV")
    r.line(f"atoms Zr-88 per Zr-89 at the end of beam .. {100 * n88:.2f} %")
    for d in (0, 7, 14, 21, 28):
        f = a0 * 2 ** (d * 24 / t89 - d * 24 / t88)
        r.line(f"activity Zr-88 over Zr-89 after {d:2d} d .. {100 * f:.3f} %")
    r.line()


def half_lives(r: Report) -> None:
    rows = []
    names = ["F-18", "C-11", "Ga-68", "Te-131m", "Tb-161", "Ga-66"]
    r.line("Same half-life in two evaluations (ENSDF, NUBASE2020)")
    for k, n in enumerate(names):
        d = data.nuc(n)
        a, b = d["half_life"], d["alt_nubase2020"]
        s = math.hypot(a["unc"], b["unc"])
        z, pct = (b["value"] - a["value"]) / s, 100 * (b["value"] / a["value"] - 1)
        rows.append([k, z, pct])
        r.line(f"{n:8s} {a['value']:8.3f} +- {a['unc']:.3f} {b['value']:8.3f}"
               f" +- {b['unc']:.3f} {pct:+5.2f} % z = {z:+.1f}")
    write_csv("diagrams/data/ch03-zscore.csv", ["k", "z", "pct"], rows)


def examples(r: Report) -> None:
    """Extra numbers of the worked examples 2, 4, 5 and 9."""
    import we5_enrichment as we5
    import we8_qunc as we8
    r.line("Branching: activity that gives as many positrons as 1 MBq F-18")
    pos = {n: data.nuc(n)["beta_plus"]["intensity"] / 100
           for n in ("F-18", "Ga-68", "Rb-82", "Cu-64", "Zr-89")}
    r.line("  ".join(f"{n} {pos['F-18'] / v:.2f} MBq"
                     for n, v in pos.items()))
    r.line()
    r0 = data.reg("nuclear_models.r0_charge_fm")
    r.line("Example 4: lab energy at which half of head-on protons get in")
    mp = model.mass_mev("H-1")
    for name, z, a in (("Ni-64", 28, 64), ("Y-89", 39, 89)):
        mx = model.mass_mev(name)
        lo, hi = 2.0, 9.0
        for _ in range(50):
            e = 0.5 * (lo + hi)
            p = model.wkb_penetration(1, z, model.e_cm(e, mp, mx),
                                      mp * mx / (mp + mx),
                                      model.coulomb_barrier(1, 1, z, a, r0))
            lo, hi = (e, hi) if p < 0.50 else (lo, e)
        r.line(f"p + {name} ........ {e:.2f} MeV")
    r.line()
    r.line("Example 5: Cu-64 purity against enrichment and waiting time")
    e_in, e_out = data.reg("targets_ch03.ni_window_MeV")
    t_irr = data.reg("targets_ch03.ni_irradiation_h")
    rows = []
    ref = None
    for enr in (0.90, 0.95, 0.99):
        rt = we5.rates(model.mixture("Ni-64", enr, we5.NI), e_in, e_out)
        ref = ref or rt["Cu-64"]
        rows.append([enr, rt["Cu-64"] / ref] + [
            we5.copper_purity(we5.activities(rt, t_irr, t))
            for t in (0, 1, 2, 4)])
    r.table(["theta", "Cu-64", "EOB", "+1 h", "+2 h", "+4 h"], rows,
            [".2f", ".3f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Example 9: IAEA thresholds against the non-relativistic formula,")
    r.line("cut (not rounded) after the third decimal")
    rows = []
    for key, rx in we8.CHECKS:
        pub = data.reg(f"iaea_thresholds.{key}")
        ex = model.reaction_threshold(rx) if rx.q() < 0 else rx.q()
        nr = (model.reaction_threshold(rx, exact=False) if rx.q() < 0
              else rx.q())
        rows.append([rx.label(), ex, nr, math.floor(nr * 1000) / 1000, pub])
    r.table(["reaction", "exact", "non-rel", "cut", "IAEA"], rows,
            ["s", ".4f", ".4f", ".3f", ".3f"])
    r.line()


def main() -> None:
    r = Report()
    sizes(r)
    semf_terms()
    beta(r)
    doors(r)
    steps()
    penetration()
    track(r)
    growth(r)
    purity(r)
    carrier(r)
    zr88(r)
    half_lives(r)
    r.line()
    examples(r)
    r.save("companion/ch03/expected/story.txt")


if __name__ == "__main__":
    main()
