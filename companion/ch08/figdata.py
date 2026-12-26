"""Chapter 8 (v5): plot data of the new figures that the older programs do not
write. Every curve comes from the functions the lessons use.

    python companion/ch08/figdata.py
"""
from __future__ import annotations

import math

import numpy as np

import lessons
import we3_collapse
from scipy import stats

from common import data, model, nu_bar, nxv, u238_resonances
from homayoun.report import Report, write_csv

DAT = "diagrams/data/"
OUT = "companion/ch08/expected/"


def thinthick():
    """The 6.67 eV resonance: the same atom at three dilutions (narrow
    resonance flux, 293.6 K), flux and capture per atom."""
    rows, awr, R = u238_resonances()
    res = [rows[0]]
    E = np.geomspace(3.0, 15.0, 400001)
    cap, el, sp = model.slbw(E, res, awr, R, 293.6)
    sds = [10.0, 837.0, 1.0e5]
    lnE = np.log(E)
    r = Report()
    r.line("6.67 eV resonance, 293.6 K, narrow-resonance flux, per U-238 atom")
    out, flux = [], []
    for sd in sds:
        f = (sp + sd) / (cap + el + sd)
        flux.append(f)
        inside = (np.abs(E - rows[0][0]) < 0.1)
        tot = np.trapezoid(cap * f, lnE)
        out.append([sd, f.min(), tot, np.trapezoid((cap * f)[inside], lnE[inside]) / tot])
    r.table(["sigma_d b", "flux at peak", "capture integral b", "share within 0.1 eV"], out,
            [".0f", ".4f", ".1f", ".3f"])
    r.save(OUT + "fig_thinthick.txt")
    i = np.where((E > 5.6) & (E < 7.8))[0][::120]
    write_csv(DAT + "ch08-thinthick.csv", ["E", "sig", "thick", "mix", "thin", "rthick", "rmix", "rthin"],
              [[E[k], cap[k] / 1000, *[f[k] for f in flux], *[max(cap[k] * f[k], 1e-3) for f in flux]] for k in i])


def wrong_average():
    """U-235 fission, 1/v, in the group 0.625 eV to 5.53 keV, against lethargy."""
    s0 = nxv("U-235", "sigma_f")
    E = np.geomspace(0.625, 5530.0, 200)
    write_csv(DAT + "ch08-wrongavg.csv", ["E", "s"], [[e, s0 * math.sqrt(0.0253 / e)] for e in E])


def counts():
    """Hydrogen, 10 keV to 1 eV: how many collisions each neutron makes
    (1 + Poisson), and how many of 100 survive that many (c = 1/1.05)."""
    u, c = math.log(1e4), 1 / 1.05
    write_csv(DAT + "ch08-counts.csv", ["n", "p", "c"],
              [[n, 100 * stats.poisson(u).pmf(n - 1), 100 * c ** n] for n in range(1, 23)])


def crowd():
    """Flux per unit lethargy for one neutron per cm3 and s slowing down at
    1 eV: 1/(xi Sigma_s), five media."""
    from common import mixture, moderator, xs_func, MASS_RATIO
    rows = []
    mix = mixture()
    media = [moderator("H2O")["nuclides"], [(n, mix[n]) for n in ("H-1", "O-16")],
             moderator("D2O")["nuclides"], moderator("Be")["nuclides"], moderator("graphite")["nuclides"]]
    r = Report()
    for k, comp in enumerate(media):
        xs = sum(N * model.BARN * float(xs_func(n)(1.0)) * model.xi(MASS_RATIO[n]) for n, N in comp)
        if k == 1:
            xs += mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free") * model.xi(MASS_RATIO["Al-27"])
        rows.append([k, 1 / xs])
    r.table(["medium", "1/(xi Ss) cm"], rows, ["d", ".3f"])
    r.save(OUT + "fig_crowd.txt")
    write_csv(DAT + "ch08-crowd.csv", ["k", "phi"], rows)


def landings():
    """Where 60 neutrons land on hydrogen on their way from 15 to 3 eV
    (seed 8), and which landings fall within 65 meV of 6.67 eV."""
    rng = np.random.default_rng(8)
    hit, miss = [], []
    for row in range(1, 61):
        E = 15.0 * rng.random()                        # first landing below 15 eV is uniform
        while E > 3.0:
            (hit if abs(E - 6.674) < 0.065 else miss).append([E, row])
            E *= rng.random()
    write_csv(DAT + "ch08-landings.csv", ["E", "row"], miss)
    write_csv(DAT + "ch08-landings-hit.csv", ["E", "row"], hit)
    r = Report()
    r.kv("landings between 3 and 15 eV", len(hit) + len(miss), "d")
    r.kv("landings within 65 meV of 6.674 eV", len(hit), "d")
    r.save(OUT + "fig_landings.txt")


def trap():
    """Chance that the next collision is a capture, against energy, in the
    HRR-like mixture (837 b): at 0 K and 293.6 K."""
    rows, awr, R = u238_resonances()
    E = np.linspace(6.3, 7.05, 1501)
    c0, e0, _ = model.slbw(E, [rows[0]], awr, R, 0.0)
    c1, e1, _ = model.slbw(E, [rows[0]], awr, R, 293.6)
    p0, p1 = 100 * c0 / (c0 + e0 + 837.0), 100 * c1 / (c1 + e1 + 837.0)
    r = Report()
    for name, p in (("0 K", p0), ("293.6 K", p1)):
        m = E[p > 50]
        r.kv(f"width with capture chance above 50 %, {name}", (m[-1] - m[0]) * 1e3, ".0f", "meV")
        r.kv(f"largest capture chance, {name}", p.max(), ".1f", "%")
    r.save(OUT + "fig_trap.txt")
    write_csv(DAT + "ch08-trap.csv", ["E", "cold", "warm"], np.array([E, p0, p1]).T[::3].tolist())


def shares():
    """Share of the seven strongest U-238 resonances in the capture, for an
    infinitely dilute atom and in the HRR-like mixture."""
    import resonance_shares
    sd, total, rows, cum = resonance_shares.solve()
    tot_inf = sum(x[2] for x in rows)
    rows = sorted(rows[:7], key=lambda x: x[0])
    write_csv(DAT + "ch08-shares.csv", ["k", "thin", "mix"],
              [[k, 100 * x[2] / tot_inf, 100 * x[3] / total] for k, x in enumerate(rows)])
    r = Report()
    r.table(["E0 eV", "share dilute %", "share mixture %"],
            [[x[0], 100 * x[2] / tot_inf, 100 * x[3] / total] for x in rows], [".2f", ".1f", ".1f"])
    r.save(OUT + "fig_shares.txt")


def doppler_gain():
    """Rise of the shielded integral from 293.6 to 600 K against dilution."""
    res, awr, R = u238_resonances()
    E = np.unique(np.concatenate([np.geomspace(0.8, 1100.0, 200001)]
                                 + [x[0] + np.linspace(-6, 6, 4001) * (x[1] + x[2] + model.doppler_width(x[0], awr, 600.0)) for x in res]))
    E = E[E > 0.8]
    a, b = (model.slbw(E, res, awr, R, T) for T in (293.6, 600.0))
    rows = []
    for sd in np.geomspace(5, 1e6, 60):
        i1, i2 = (model.ri_numeric(E, c, e, s, sd, "NR") for c, e, s in (a, b))
        rows.append([sd, 100 * (i2 / i1 - 1)])
    write_csv(DAT + "ch08-dopplergain.csv", ["sd", "gain"], rows)
    k = int(np.argmax([x[1] for x in rows]))
    r = Report()
    r.kv("largest rise", rows[k][1], ".1f", "%")
    r.kv("at dilution", rows[k][0], ".0f", "b")
    for sd in (9.6, 837.0, 1e5):
        r.kv(f"rise at {sd:g} b", float(np.interp(math.log(sd), np.log([x[0] for x in rows]), [x[1] for x in rows])), ".1f", "%")
    r.save(OUT + "fig_dopplergain.txt")


def mesh():
    """The 6.67 eV capture peak and what a lethargy step of 0.1 sees of it:
    one sample at the middle of each step (steps from 12 eV down)."""
    rows, awr, R = u238_resonances()
    E = np.linspace(5.6, 8.0, 1201)
    cap = model.slbw(E, [rows[0]], awr, R, 293.6)[0]
    write_csv(DAT + "ch08-mesh.csv", ["E", "s"], [[e, max(c, 0.5)] for e, c in zip(E, cap)])
    edges = 12.0 * np.exp(-0.1 * np.arange(0, 12))
    mid = np.sqrt(edges[:-1] * edges[1:])
    s = model.slbw(mid, [rows[0]], awr, R, 293.6)[0]
    out = [[e, max(v, 0.5)] for e, v in zip(edges[:-1], s) if 5.4 < e < 8.2]
    write_csv(DAT + "ch08-mesh-coarse.csv", ["E", "s"], out)


def epi_share():
    """Epithermal share Q0/(f gW + Q0) against f for three targets."""
    items = [("mo", 51.5, 1.001), ("co", 1.99, 1.0), ("lu", 0.538, 1.758)]
    f = np.geomspace(2, 5000, 160)
    write_csv(DAT + "ch08-epi.csv", ["f", *[k for k, *_ in items]],
              [[x, *[100 * q / (x * g + q) for _, q, g in items]] for x in f])


def bars():
    """Errors of two-group sets made with 1/E between the fine groups only, and
    with a true 1/E spectrum (WE 8-3): absorption, transfer, k-infinity."""
    fg, true, flat, *rest = we3_collapse.solve()
    full = we3_collapse.true_1e(fg)
    k0, *k = [model.infinite_medium(c["sig_t"], c["S"], c["nu_sig_f"], c["chi"])[0] for c in (true, flat, full)]
    rows = [[0, *[100 * (c["sig_a"][0] / true["sig_a"][0] - 1) for c in (flat, full)]],
            [1, *[100 * (c["S"][0, 1] / true["S"][0, 1] - 1) for c in (flat, full)]],
            [2, *[100 * (x / k0 - 1) for x in k]]]
    r = Report()
    r.table(["row", "error %, 1/E between", "error %, true 1/E"], rows, [".0f", ".2f", ".2f"])
    r.save(OUT + "fig_bars.txt")
    write_csv(DAT + "ch08-weighting.csv", ["k", "err", "full"], rows)


def iteration():
    """Error of k against iteration number for the bare slab of the lesson."""
    c = lessons.eir()
    k, hist, *_ = model.two_group_slab(c, float(data.reg("slowing08.slab_width_cm")), 60)
    write_csv(DAT + "ch08-iteration.csv", ["n", "err"],
              [[i + 1, abs(h - k) * 1e5] for i, h in enumerate(hist) if abs(h - k) * 1e5 > 1e-3])


def lattice():
    """Doppler and the escape probability when only the dilution changes: the
    meat alone, the real plate (escape term 1/(N l), half of it shaded by the
    neighbour plates, ANL's published Dancoff factor), and the mixture."""
    import we2_resonance
    d = we2_resonance.solve(293.6)
    res, awr, R = u238_resonances()
    E = np.logspace(math.log10(0.625), 3.0, 200000)
    a, b = (model.slbw(E, res, awr, R, T) for T in (293.6, 600.0))
    mix = we2_resonance.mixture()
    chord = 2 * 0.051                                   # cm, meat 0.51 mm
    N_meat = mix["U-238"] * mix["V"] / (23 * 0.051 * 6.30 * 60.0) * 1e-24   # per b cm
    se = 1.0 / (N_meat * chord)
    C = float(data.reg("hrr_lattice.dancoff_anl"))
    r = Report()
    r.kv("U-238 density in the meat", N_meat, ".4e", "1/(b cm)")
    r.kv("escape term of a lone plate 1/(N l)", se, ".0f", "b")
    r.kv("Dancoff factor (ANL)", C, ".4f")
    rows = []
    for name, sd in (("meat only", 9.62), ("plates, shaded", 9.62 + (1 - C) * se),
                     ("mixture", d["s_d"]), ("lone plate", 9.62 + se)):
        i1, i2 = (model.ri_numeric(E, c, e, s, sd, "NR") for c, e, s in (a, b))
        p1, p2 = (model.escape_probability(d["N8"], i, d["xs"]) for i in (i1, i2))
        rows.append([name, sd, i1, i2, p1, p2, (p2 / p1 - 1) / (600.0 - 293.6)])
    r.table(["case", "sigma_d b", "I 293.6", "I 600", "p 293.6", "p 600", "dlnp/dT"], rows,
            ["s", ".1f", ".2f", ".2f", ".4f", ".4f", ".2e"])
    r.save(OUT + "fig_lattice.txt")


def test_buckling(fg, B2, Dth):
    """The ultra-fine equation with D(E) B2 added to the absorption, and the
    two-group constants collapsed with that spectrum. In the fundamental mode the
    current spectrum is D(E) phi(E), so D_1 = <D(E)>."""
    import we6_nonleakage
    sp, th = fg["sp"], fg["thermal"]
    tr = sum(s * (1.0 - model.mu0_lab(A)) for A, s in sp["sc"]) + sp["sig_a"]
    D = 1.0 / (3.0 * tr)
    phi, q, _ = model.slowing_down(sp["u"], sp["sc"], sp["sig_a"] + D * B2, sp["src"])
    w = phi * sp["du"]
    nf = nu_bar() * sp["sig_f"]
    phi2 = q[-1] / (th["sig_a"] + Dth * B2)
    k = float(np.dot(nf, w)) + th["nu_sig_f"] * phi2
    F = w.sum()
    sa, s12 = float(np.dot(sp["sig_a"], w) / F), float(q[-1] / F)
    c = {"sig_a": np.array([sa, th["sig_a"]]), "S": np.array([[0.0, s12], [0.0, 0.0]]),
         "sig_t": np.array([sa + s12, th["sig_a"]]),
         "nu_sig_f": np.array([float(np.dot(nf, w) / F), th["nu_sig_f"]]), "chi": np.array([1.0, 0.0])}
    return k, c, np.array([float(np.dot(D, w) / F), Dth])


def weight_leak():
    """Two-group sets made with the mixture's own and with the 1/E fast
    spectrum, and the 34-group set: k without leakage and in the bare
    HRR-size box, with the edge distance of fast neutrons (leak_mc.py). The
    errors of the fast constants cancel without leakage, not with it."""
    import finegroup as fgm
    import leak_mc
    import mg_buckling
    import we6_nonleakage
    from common import mixture
    fg, true, flat, *_ = we3_collapse.solve()
    Dth = we6_nonleakage.thermal_D(mixture())
    fine, Df = mg_buckling.constants(fg, fgm.broad_map(fg["edges"], [float(e) for e in fg["edges"]]), Dth)
    two, Davg = mg_buckling.constants(fg, fgm.broad_map(fg["edges"], [2.0e7, 0.625]), Dth, "avg")
    px, py = [float(v) / 10 for v in str(data.reg("hrr.pitch")).split("x")]
    nx, ny = [int(v) for v in str(data.reg("hrr.grid")).split("x")]
    box = (nx * px, ny * py, float(data.reg("hrr.active_height")) / 10)
    B2 = leak_mc.routes(box)[1][2]                       # fast edge distance
    full = we3_collapse.true_1e(fg)
    Dt, Dl, Du = (np.array([1 / (3 * c["sig_tr"][0]), Dth]) for c in (true, flat, full))
    k_uf, tb, Dtb = test_buckling(fg, B2, Dth)
    r = Report()
    r.kv("buckling, edge distance of fast neutrons", B2, ".5f", "1/cm2")
    rows, fast = [], []
    for name, c, D in (("34 groups", fine, Df), ("2, test-buckling spectrum, <D>", tb, Dtb),
                       ("2, own spectrum, <D>", two, Davg), ("2, own spectrum", true, Dt),
                       ("2, 1/E between groups", flat, Dl), ("2, true 1/E", full, Du)):
        k = [model.k_with_buckling(c["sig_t"], c["S"], c["nu_sig_f"], c["chi"], D, b)[0] for b in (0.0, B2)]
        rows.append([name, *k])
        if len(D) == 2:
            rem = c["sig_a"][0] + c["S"][0, 1]
            fast.append([name, rem, D[0], rem / (rem + D[0] * B2)])
    r.table(["set", "k B2=0", "k box"], rows, ["s", ".4f", ".4f"])
    r.kv("ultra-fine solution with the leakage D(E)B2, k box", k_uf, ".4f")
    r.line()
    r.table(["set", "Sigma_R1", "D1", "P_FNL"], fast, ["s", ".5f", ".4f", ".3f"])
    r.save(OUT + "fig_weightleak.txt")


def main():
    thinthick()
    counts()
    crowd()
    landings()
    trap()
    shares()
    doppler_gain()
    lattice()
    wrong_average()
    mesh()
    epi_share()
    bars()
    weight_leak()
    iteration()


if __name__ == "__main__":
    main()
