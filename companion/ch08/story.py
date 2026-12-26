"""Chapter 8 (v5) story calculations: the numbers and the plot data behind the
opening diary and the new pictures of the lessons.

    python companion/ch08/story.py

Parts
  diary       one simulated neutron in the homogenised HRR-like mixture
  typical     18 collisions on hydrogen: mean energy against typical energy
  clock       where the collisions are and where the time goes (water)
  poisson     hydrogen with absorption: average of c^n over a Poisson count
  flight      why age theory is short for water: the flight before the first
              collision, tested by removing it and by constant cross sections
  split       the age of water as first flight + correlation + later flights
  reflector   thermal albedo against thickness, four materials
  landing     chance to land inside the 6.67 eV resonance in one collision
"""
from __future__ import annotations

import math

import numpy as np
from scipy import stats

from common import (MASS_RATIO, age_from, age_table, data, lamarsh, mean_age, mixture, model,
                    moderator, nxv, pfns, u238_resonances, xs_func)
from homayoun.chapters import load
from homayoun.report import Report, write_csv

_mc = load(8, "we5_mc")                               # Chapter 1 has a we5_mc too
nuclide_list, sampler = _mc.nuclide_list, _mc.sampler

OUT = "companion/ch08/expected/"
DAT = "diagrams/data/"
V1EV = model.speed(1.0)                               # cm/s at 1 eV


# ------------------------------------------------------------ one neutron
def mixture_tables(mix, T=293.6):
    """Macroscopic tables of the mixture on a fine energy grid (1/cm)."""
    E = np.geomspace(0.3, 2.0e7, 400001)
    res, awr, R = u238_resonances()
    cap8, el8, _ = model.slbw(E, res, awr, R, T)
    v = np.sqrt(0.0253 / E)
    b = model.BARN
    s = {"H-1": mix["H-1"] * b * xs_func("H-1")(E), "O-16": mix["O-16"] * b * xs_func("O-16")(E),
         "Al-27": np.full(len(E), mix["Al-27"] * b * nxv("Al-27", "sigma_s_free")),
         "U-238": mix["U-238"] * b * el8}
    sf = mix["U-235"] * b * nxv("U-235", "sigma_f") * v
    a = {"U-238": mix["U-238"] * b * cap8,
         "U-235": sf + mix["U-235"] * b * nxv("U-235", "sigma_g") * v,
         "other": mix["Al-27"] * b * nxv("Al-27", "sigma_g") * v
         + mix["H-1"] * b * xs_func("H-1", "capture_b")(E)}
    return E, s, a, sf


def one_history(rng, tab, E0, Ec):
    Eg, s, a, _ = tab
    names = list(s)
    lg = np.log(Eg)
    E, t = E0, 0.0
    pos, w = np.zeros(3), rng.normal(size=3)
    w /= np.linalg.norm(w)
    log = [(0, "-", E, 0.0, 0.0)]
    n = 0
    while E > Ec:
        i = min(len(Eg) - 1, int(np.searchsorted(lg, math.log(E))))
        ss = np.array([s[k][i] for k in names])
        sa = sum(a[k][i] for k in a)
        st = ss.sum() + sa
        d = -math.log(rng.random()) / st
        pos = pos + w * d
        t += d / (V1EV * math.sqrt(E))
        n += 1
        if rng.random() < sa / st:
            log.append((n, "absorbed", E, t, float(np.linalg.norm(pos))))
            return log, False
        k = names[int(np.searchsorted(np.cumsum(ss) / ss.sum(), rng.random()))]
        A = MASS_RATIO[k]
        mu = 2 * rng.random() - 1
        E = E * float(model.energy_ratio(mu, A))
        w = model.rotate(w[None, :], np.array([(1 + A * mu) / math.sqrt(A * A + 2 * A * mu + 1)]), rng)[0]
        log.append((n, k, E, t, float(np.linalg.norm(pos))))
    return log, True


def diary():
    """The neutron of the opening page: born near 2 MeV, 16 to 20 collisions,
    lands between two U-238 traps and crosses the 6.67 eV one. Seed fixed."""
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    tab = mixture_tables(mixture())
    rng = np.random.default_rng(1934)
    n_try = 0
    while True:
        n_try += 1
        log, ok = one_history(rng, tab, 2.0e6, Ec)
        if not ok or not 15 <= log[-1][0] <= 19:
            continue
        es = [x[2] for x in log]
        near = [e for e in es if 7.0 < e < 20.0]
        if near and any(21.0 < e < 36.0 for e in es):
            break
    r = Report()
    r.line("One simulated neutron, 2 MeV, HRR-like mixture (seed 1934, history %d)" % n_try)
    r.table(["collision", "nucleus", "E after (eV)", "time (ns)", "distance (cm)"],
            [[x[0], x[1], x[2], x[3] * 1e9, x[4]] for x in log], ["", "", ".3g", ".1f", ".1f"])
    r.save(OUT + "story_diary.txt")
    write_csv(DAT + "ch08-diary.csv", ["n", "E", "t", "r"],
              [[x[0], x[2], max(x[3] * 1e6, 1e-5), x[4]] for x in log])
    return log


# ------------------------------------------------------------ mean and typical
def typical():
    n = 18
    E0 = 2.0e6
    g = stats.gamma(n)                               # ln(E0/E) after n collisions
    r = Report()
    r.line("18 collisions on hydrogen from 2 MeV: ln(E0/E) is gamma distributed")
    r.kv("mean energy E0/2^18", E0 / 2 ** n, ".2f", "eV")
    r.kv("median energy", E0 * math.exp(-g.ppf(0.5)), ".4f", "eV")
    r.kv("exp(mean of ln E)", E0 * math.exp(-n), ".4f", "eV")
    u_mean = math.log(E0 / (E0 / 2 ** n))
    r.kv("share of neutrons above the mean energy", g.cdf(u_mean), ".4f")
    for E in (1.0, 10.0, 100.0, 1000.0):
        r.kv(f"share above {E:g} eV", g.cdf(math.log(E0 / E)), ".5f")
    # share of the total energy carried by the top 1 % and 5 %
    u = np.linspace(1e-6, 60, 600001)
    p = g.pdf(u) * np.exp(-u)
    tot = np.trapezoid(p, u)
    for q in (0.01, 0.05):
        m = u <= g.ppf(q)
        r.kv(f"energy carried by the fastest {q:.0%}", np.trapezoid(p[m], u[m]) / tot, ".3f")
    r.save(OUT + "story_typical.txt")
    lgE = np.linspace(-6, 5, 441)
    uu = np.log(E0 / 10 ** lgE)
    write_csv(DAT + "ch08-typical.csv", ["E", "p"],
              [[10 ** x, g.pdf(y) * math.log(10)] for x, y in zip(lgE, uu)])


# ------------------------------------------------------------ the clock
def clock():
    """Water, 2 MeV to 1 eV: share of collisions and of time per decade,
    with the ENDF cross sections. dt = du / (xi Sigma_s v), dn = du/xi."""
    comp = moderator("H2O")["nuclides"]
    u = np.linspace(0, math.log(2e6), 200001)
    E = 2e6 * np.exp(-u)
    st = sum(N * model.BARN * xs_func(n)(E) for n, N in comp)
    xs = sum(N * model.BARN * xs_func(n)(E) * model.xi(MASS_RATIO[n]) for n, N in comp)
    xi = xs / st
    v = V1EV * np.sqrt(E)
    dn, dt, ds = 1 / xi, 1 / (xs * v), 1 / xs
    tot = [np.trapezoid(y, u) for y in (dn, dt, ds)]
    r = Report()
    r.line("Water, 2 MeV -> 1 eV, continuous slowing down with ENDF cross sections")
    r.kv("collisions", tot[0], ".1f")
    r.kv("time", tot[1] * 1e6, ".2f", "us")
    r.kv("path length", tot[2], ".1f", "cm")
    rows, csv = [], []
    edges = [2e6, 1e5, 1e4, 1e3, 1e2, 1e1, 1.0]
    for hi, lo in zip(edges[:-1], edges[1:]):
        m = (E <= hi) & (E >= lo)
        sh = [np.trapezoid(y[m], u[m]) / t for y, t in zip((dn, dt, ds), tot)]
        rows.append([f"{hi:g}-{lo:g}", *sh])
        csv.append([len(csv), *[100 * s for s in sh]])
    r.table(["energy (eV)", "collisions", "time", "path"], rows, ["", ".3f", ".3f", ".3f"])
    r.save(OUT + "story_clock.txt")
    write_csv(DAT + "ch08-clock.csv", ["k", "coll", "time", "path"], csv)


# ------------------------------------------------------------ Poisson average
def poisson():
    r = Report()
    r.line("Hydrogen, Sa/Ss = 0.05 constant, 10 keV -> 1 eV")
    c = 1 / 1.05
    u = math.log(1e4)
    k = np.arange(0, 80)
    pk = stats.poisson(u).pmf(k)
    r.kv("mean number of collisions 1 + u", 1 + u, ".2f")
    r.kv("c to the mean number", c ** (1 + u), ".4f")
    r.kv("average of c^(1+k), k Poisson", float(np.sum(pk * c ** (1 + k))), ".5f")
    r.kv("closed form c exp(-(1-c)u)", c * math.exp(-(1 - c) * u), ".5f")
    r.save(OUT + "story_poisson.txt")


# ------------------------------------------------------------ the missing flight
def _walk(rng, n, E0, nuclides, Ec, skip_first=False):
    """<r^2>/6 at the cut-off; skip_first drops the flight of the source neutron."""
    E = E0.copy()
    pos, w = np.zeros((n, 3)), rng.normal(size=(n, 3))
    w /= np.linalg.norm(w, axis=1)[:, None]
    alive = E > Ec
    first = True
    while alive.any():
        i = np.where(alive)[0]
        sig = np.array([f(E[i]) for _, f in nuclides])
        st = sig.sum(0)
        d = -np.log(rng.random(i.size)) / st
        if not (first and skip_first):
            pos[i] += w[i] * d[:, None]
        first = False
        which = (rng.random(i.size)[None, :] > np.cumsum(sig, 0) / st).sum(0)
        A = np.array([a for a, _ in nuclides])[which]
        mu = 2 * rng.random(i.size) - 1
        a_ = ((A - 1) / (A + 1)) ** 2
        w[i] = model.rotate(w[i], (1 + A * mu) / np.sqrt(A * A + 2 * A * mu + 1), rng)
        E[i] *= ((1 + a_) + (1 - a_) * mu) / 2
        alive[i] = E[i] > Ec
    r2 = (pos ** 2).sum(1)
    return r2.mean() / 6, r2.std(ddof=1) / 6 / math.sqrt(n)


def flight():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    n = 200000
    samp = sampler()
    r = Report()
    r.line(f"Age to {Ec:g} eV, fission spectrum, {n} histories, cm^2")
    rows, bars = [], []
    for j, m in enumerate(("H2O", "D2O", "Be", "graphite")):
        comp = moderator(m)["nuclides"]
        nl = nuclide_list(comp)
        rng = np.random.default_rng(88 + j)
        E0 = samp(rng, n)
        at = mean_age(comp, Ec, table=age_table(comp))
        l1 = 1 / sum(f(E0) for _, f in nl)
        ff = float(np.mean(2 * l1 ** 2) / 6)
        full, e1 = _walk(np.random.default_rng(188 + j), n, E0, nl, Ec)
        cut, e2 = _walk(np.random.default_rng(288 + j), n, E0, nl, Ec, True)
        rows.append([m, at, full, e1, ff, cut, e2])
        bars.append([j, at, full, float(lamarsh("fast_group", m)["tau_cm2"])])
    r.table(["moderator", "age theory", "MC", "+-", "first flight 2l^2/6", "MC w/o 1st flight", "+-"],
            rows, ["", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    # the same for water with constant (1 eV) cross sections
    comp = moderator("H2O")["nuclides"]
    nl = [(float(MASS_RATIO[a]), (lambda s: lambda e: np.full(np.shape(e), s))(N * model.BARN * float(xs_func(a)(1.0))))
          for a, N in comp]
    st = sum(float(f(1.0)) for _, f in nl)
    tr = sum(float(f(1.0)) * (1 - model.mu0_lab(A)) for A, f in nl)
    xs = sum(float(f(1.0)) * model.xi(A) for A, f in nl)
    at = math.log(2e6 / Ec) / (3 * tr * xs)
    E0 = np.full(n, 2e6)
    full, e1 = _walk(np.random.default_rng(388), n, E0, nl, Ec)
    r.line()
    r.line("water with constant cross sections (1 eV values), 2 MeV source")
    r.kv("age theory", at, ".2f", "cm2")
    r.kv("Monte Carlo", full, ".2f", "cm2")
    r.kv("statistical error", e1, ".2f", "cm2")
    r.kv("first flight 2 l^2/6", 2 / st ** 2 / 6, ".2f", "cm2")
    r.save(OUT + "story_flight.txt")
    write_csv(DAT + "ch08-agebars.csv", ["k", "at", "mc", "table"], bars)


def _parts(rng, E0, nuclides, Ec):
    """Final distance vector and the vector of the first flight alone."""
    n = len(E0)
    E = E0.copy()
    pos, w = np.zeros((n, 3)), rng.normal(size=(n, 3))
    w /= np.linalg.norm(w, axis=1)[:, None]
    first = None
    i = np.arange(n)
    while i.size:
        sig = np.array([f(E[i]) for _, f in nuclides])
        st = sig.sum(0)
        pos[i] += w[i] * (-np.log(rng.random(i.size)) / st)[:, None]
        if first is None:
            first = pos.copy()
        which = (rng.random(i.size)[None, :] > np.cumsum(sig, 0) / st).sum(0)
        A = np.array([a for a, _ in nuclides])[which]
        mu = 2 * rng.random(i.size) - 1
        a_ = ((A - 1) / (A + 1)) ** 2
        w[i] = model.rotate(w[i], (1 + A * mu) / np.sqrt(A * A + 2 * A * mu + 1), rng)
        E[i] *= ((1 + a_) + (1 - a_) * mu) / 2
        i = i[E[i] > Ec]
    return pos, first


def split():
    """Where the age of water comes from. The distance vector is r = d1 + R, so
    <r^2> = <d1^2> + 2 <d1.R> + <R^2>: first flight, its correlation with the
    later flights, and the later flights among themselves. Also the share of
    neutrons that become thermal beyond 20 cm, the age to 1.46 eV (the energy of
    the indium resonance, where the age of water is measured) and pure hydrogen."""
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    n = 400000
    # The cross sections are averages over intervals with an edge at 1.995 MeV (H-1 3.11 b
    # below, 2.73 b above, 2.90 b at 2 MeV). A source of one energy is therefore put
    # in the middle of the interval 2.0-2.5 MeV, where the average is the true value.
    samp = sampler()
    h2o = moderator("H2O")["nuclides"]
    h = [x for x in h2o if x[0] == "H-1"]
    cases = [("water, fission", h2o, None, Ec), ("water, 2.25 MeV", h2o, 2.25e6, Ec),
             ("water, to 1.46 eV", h2o, None, 1.46), ("hydrogen of water, 2.25 MeV", h, 2.25e6, Ec)]
    r = Report()
    r.line(f"<r^2>/6 in cm^2 and its three parts, {n} histories")
    rows, tails = [], []
    for j, (name, comp, E0, cut) in enumerate(cases):
        rng = np.random.default_rng(588 + j)
        E = samp(rng, n) if E0 is None else np.full(n, E0)
        pos, d1 = _parts(rng, E, nuclide_list(comp), cut)
        R = pos - d1
        r2 = (pos ** 2).sum(1)
        tab = age_table(comp)
        at = mean_age(comp, cut, table=tab) if E0 is None else age_from(*tab, E0, cut)
        rows.append([name, at, r2.mean() / 6, r2.std(ddof=1) / 6 / math.sqrt(n), (d1 ** 2).sum(1).mean() / 6,
                     2 * (d1 * R).sum(1).mean() / 6, (R ** 2).sum(1).mean() / 6])
        if j == 0:
            q = float((r2 > 400.0).mean())
            tails = [q, math.sqrt(q * (1 - q) / n)]
    r.table(["case", "theory", "MC", "+-", "first", "corr.", "rest"],
            rows, ["", ".1f", ".1f", ".2f", ".1f", ".1f", ".1f"])
    w = rows[0]
    r.kv("water, fission: shares first, correlation, rest",
         ", ".join(f"{100 * x / w[2]:.0f} %" for x in w[4:]))
    r.kv("water, fission: share that ends beyond 20 cm", 100 * tails[0], ".2f", "%")
    r.kv("statistical error", 100 * tails[1], ".2f", "%")
    r.save(OUT + "story_split.txt")


# ------------------------------------------------------------ reflector
def reflector():
    mods = ["H2O", "Be", "graphite", "D2O"]
    rows = []
    for x in np.linspace(0, 60, 121):
        line = [x]
        for m in mods:
            t = lamarsh("moderators_20C", m)
            D, L = float(t["D_cm"]), float(t["L_cm"])
            g = 2 * D / L / math.tanh((x + 2.13 * D) / L)
            line.append((1 - g) / (1 + g) if x > 0 else 0.0)
        rows.append(line)
    write_csv(DAT + "ch08-reflector.csv", ["w", "h2o", "be", "c", "d2o"], rows)
    r = Report()
    r.table(["w cm", "H2O", "Be", "graphite", "D2O"], [x for x in rows if x[0] % 10 == 0],
            [".0f", ".3f", ".3f", ".3f", ".3f"])
    r.save(OUT + "story_reflector.txt")


# ------------------------------------------------------------ landing on a trap
def landing():
    res, _, _ = u238_resonances()
    E0, Gn, Gg = res[0] if abs(res[0][0] - 6.67) < 0.1 else [x for x in res if abs(x[0] - 6.67) < 0.1][0]
    G = Gn + Gg
    r = Report()
    r.kv("resonance energy", E0, ".4f", "eV")
    r.kv("total width", G * 1e3 if G < 1 else G, ".3f", "meV")
    g = G if G < 1 else G / 1e3
    r.kv("lethargy width G/E", g / E0, ".5f")
    for lo, hi in ((E0 - g / 2, E0 + g / 2), (E0 - 0.0647, E0 + 0.0647), (E0 - 0.25, E0 + 0.25)):
        r.kv(f"H: expected landings in {lo:.3f}-{hi:.3f} eV", math.log(hi / lo), ".4f")
    r.save(OUT + "story_landing.txt")


def main():
    diary()
    typical()
    clock()
    poisson()
    reflector()
    landing()
    flight()
    split()


if __name__ == "__main__":
    main()
