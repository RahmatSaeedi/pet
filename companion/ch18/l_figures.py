"""Data of the Chapter 18 drawings that no lesson program writes itself.
Every curve uses the chapter's own functions (model.py) and data; the random
traces have a fixed seed.

    python companion/ch18/l_figures.py
"""
import math

import numpy as np

from common import Report, csv, data, i0, model, position, save, sigma0

rep = Report()


def counter() -> None:
    """Field of the teaching counter, split where the avalanche starts."""
    a, b, v, rc = 0.0025, 1.27, 1200.0, 0.0193
    r = np.geomspace(a, b, 80)
    csv("counter", ["r", "E"], [[x, model.coax_field(v, a, b, x)] for x in r])
    r = np.geomspace(a, rc, 30)
    csv("counter-av", ["r", "E"], [[x, model.coax_field(v, a, b, x)] for x in r])
    rep.kv("field at the wire / at r_c / at the wall",
           ", ".join(f"{model.coax_field(v, a, b, x):.3g}" for x in (a, rc, b)), "", "V/cm")


def trace(rng, n_mean: float, q: float, width: float, t: np.ndarray) -> np.ndarray:
    """Sum of n pulses (fast rise, exponential tail), each of area q."""
    n = rng.poisson(n_mean * (1 + 10 * width))
    t0 = rng.uniform(-10 * width, 1.0, n)
    y = np.zeros_like(t)
    for s in t0:
        d = t - s
        m = d > 0
        y[m] += q * d[m] / width ** 2 * np.exp(-d[m] / width)
    return y


def pulses() -> None:
    rng = np.random.default_rng(1818)
    t = np.linspace(0, 1, 901)
    w = 0.006
    for name, n in (("low", 7), ("mid", 120), ("high", 12000)):
        y = trace(rng, n, 1.0 / n, w, t)         # divided by its own mean
        csv(f"pulses-{name}", ["t", "y"], list(zip(t, y)))
        rep.kv(f"trace {name}: pulses per window, std/mean of the trace",
               f"{n}, {y.std() / y.mean():.3f}")


def campbell() -> None:
    rng = np.random.default_rng(1909)
    t = np.linspace(0, 1, 901)
    w = 0.006
    for name, n in (("big", 600), ("small", 60000)):
        y = trace(rng, n, 1.0 / n, w, t)
        csv(f"campbell-{name}", ["t", "y"], list(zip(t, y)))
        rep.kv(f"Campbell {name}: pulses, mean, std", f"{n}, {y.mean():.3f}, {y.std():.4f}")


def limits() -> None:
    """Two normal curves of the net counts: no source, and mean = L_D."""
    b = 400.0
    s0 = math.sqrt(2 * b)
    lc = 1.645 * s0
    ld = 1.645 ** 2 + 2 * lc
    s1 = math.sqrt(ld + s0 ** 2)

    def g(x, m, s):
        return 100 * math.exp(-0.5 * ((x - m) / s) ** 2) / (s * math.sqrt(2 * math.pi))
    xs = np.linspace(-90, 200, 291)
    csv("limits", ["x", "none", "source"], [[x, g(x, 0, s0), g(x, ld, s1)] for x in xs])
    csv("limits-alpha", ["x", "y"], [[x, g(x, 0, s0)] for x in np.linspace(lc, 110, 60)])
    csv("limits-beta", ["x", "y"], [[x, g(x, ld, s1)] for x in np.linspace(-20, lc, 60)])
    rep.kv("L_C, L_D", f"{lc:.2f}, {ld:.2f}", "", "counts")


def decayline() -> None:
    """Best paralyzable fit (we4) and the straight line in the coordinates m, m e^(lt)."""
    lam = 2.0e-4
    rows = []
    for t in np.linspace(0, 14400, 80):
        n_np, n_p = 120002.5 * math.exp(-lam * t), 118416.2 * math.exp(-lam * t)
        m1 = model.nonpar_obs(n_np, 4.007e-6)
        m2 = model.par_obs(n_p, 3.280e-6)
        rows.append([m1 / 1e3, m1 * math.exp(lam * t) / 1e3, m2 / 1e3, m2 * math.exp(lam * t) / 1e3])
    csv("decayline", ["m1", "y1", "m2", "y2"], rows)
    pts = [(0, 81064.5), (1800, 62689.2), (3600, 47336.2), (5400, 34991.5), (7200, 25531.4),
           (10800, 13113.7), (14400, 6561.7)]
    csv("decaypts", ["m", "y"], [[m / 1e3, m * math.exp(lam * t) / 1e3] for t, m in pts])


def cdshare() -> None:
    """Epithermal share of the captures in a bare foil, 1/R_Cd (Hogdahl)."""
    # f of the four positions read from A-100 (Chapter 6): the trap value is
    # the book's Monte Carlo mean over the water-filled trap
    pos = [("core", "in-core"), ("trap", "flux trap"),
           ("graphite", "graphite reflector"), ("pneumatic", "pneumatic")]
    s, i = {}, {}
    for el, nuc in (("Au", "Au-197"), ("Co", "Co-59"), ("Mn", "Mn-55")):
        s[el], i[el] = sigma0(nuc), i0(nuc)
    rows = []
    for k, (name, where) in enumerate(pos):
        f = position(where)[1]
        sh = [100 / (1 + f * s[e] / i[e]) for e in ("Au", "Co", "Mn")]
        rows.append([k] + sh)
        rep.kv(f"epithermal share Au, Co, Mn: {name} (f = {f})",
               ", ".join(f"{x:.1f}" for x in sh), "", "%")
    csv("cdshare", ["k", "Au", "Co", "Mn"], rows)


def shield() -> None:
    """Uncollided fraction at depth x (fraction of the thickness), normal
    incidence; optical thicknesses from l_corrections (Doppler-broadened
    peak at the pool temperature, 2200 m/s for the thermal curve)."""
    import l_corrections as lc
    t_res, t_th, t_alloy = lc.foil_taus()
    csv("shield", ["x", "res", "th", "alloy"],
        [[x, math.exp(-t_res * x), math.exp(-t_th * x), math.exp(-t_alloy * x)]
         for x in np.linspace(0, 1, 51)])
    rep.kv("optical thickness: peak, thermal, alloy peak",
           f"{t_res:.3f}, {t_th:.4f}, {t_alloy:.4f}")
    rep.kv("pure Au 25 um: fraction left at x = 0.1, 0.5, 1",
           ", ".join(f"{math.exp(-t_res * x):.3f}" for x in (0.1, 0.5, 1.0)))


def spectrum(phi_th: float, phi_epi: float, phi_f: float, e: np.ndarray) -> np.ndarray:
    """Flux per unit lethargy of the three-component teaching spectrum."""
    kt = 8.617333e-5 * 311.0
    phi_m = phi_th * 2 / math.sqrt(math.pi) * math.sqrt(311.0 / 293.6)
    max_ = phi_m * (e / kt) ** 2 * np.exp(-e / kt)
    epi = phi_epi / (1 + (4.9 * kt / e) ** 7) / (1 + (e / 3.0e5) ** 2)
    em = e / 1e6
    chi = 0.4865 * np.sinh(np.sqrt(2 * em)) * np.exp(-em)
    return max_ + epi + phi_f * em * chi


def twospectra() -> None:
    e = np.geomspace(1e-3, 1.2e7, 420)
    a = spectrum(3.1e13, 5.7407e12, 2.0e13, e)
    epi2 = 5.7407e12 - 98.65 * 3.1e13 / 1550
    b = spectrum(6.2e13, epi2, 2.0e13, e)
    csv("twospectra", ["E", "a", "b"], [[x, p / 1e13, q / 1e13] for x, p, q in zip(e, a, b)])
    r1 = 98.65 * 3.1e13 + 1550 * 5.7407e12
    r2 = 98.65 * 6.2e13 + 1550 * epi2
    rep.kv("second spectrum phi_epi", epi2, ".4e", "1/(cm2 s)")
    rep.kv("bare gold rate, second / first", r2 / r1, ".6f")
    g = np.geomspace(1e-3, 1e3, 260)
    s = spectrum(3.1e13, 5.7407e12, 0.0, g)
    csv("answer", ["E", "y"], [[x, p / 1e13] for x, p in zip(g, s)])
    m = g <= 0.625
    csv("answer-g2", ["E", "y"], [[x, p / 1e13] for x, p in zip(g[m], s[m])])


def factors_history() -> None:
    """Activity of a foil in units of the saturation activity; each stage one half-life."""
    rows = []
    for x in np.linspace(0, 3, 121):
        if x <= 1:
            a = 1 - 2 ** (-x)
        else:
            a = 0.5 * 2 ** (-(x - 1))
        rows.append([x, a])
    csv("history", ["x", "A"], rows)
    csv("history-count", ["x", "A"], [[x, 0.5 * 2 ** (-(x - 1))] for x in np.linspace(2, 3, 31)])
    rep.kv("F_s, F_d, F_c for one half-life each", f"0.500, 0.500, {0.5 / math.log(2):.4f}")


if __name__ == "__main__":
    counter()
    pulses()
    campbell()
    limits()
    decayline()
    cdshare()
    shield()
    twospectra()
    factors_history()
    save(rep, "l_figures")
