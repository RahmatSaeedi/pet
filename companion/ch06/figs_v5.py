"""Chapter 6, v5 figures and the few numbers they need that no other lesson
program prints: one neutron's staircase, 100 collisions by outcome, the
absorption path of materials, the rectangle picture, the flux dip inside a
shielded resonance, the cadmium-cut spectrum, and the real slowing-down path
in water with the energy dependence of hydrogen."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
import lesson_cadmium as lcd
import lesson_spectrum as lsp
from homayoun import data
from homayoun.report import Report, write_csv

E1, E2 = 2.0e6, 0.025


def staircase(seed):
    """One history in water and one in graphite: energy after each collision."""
    rng = np.random.default_rng(seed)
    sh, so = inp.xs("H-1", "sigma_s_free"), inp.xs("O-16", "sigma_s_free")
    p_h = 2 * sh / (2 * sh + so)
    out = {}
    for med in ("water", "graphite"):
        e, trace = E1, [E1]
        while e > E2:
            if med == "water":
                a = inp.awr_of("H-1" if rng.random() < p_h else "O-16")
            else:
                a = inp.awr_of("C")
            al = m.alpha(a)
            e *= al + (1.0 - al) * rng.random()
            trace.append(e)
        out[med] = trace
    return out


def shares():
    """Shares (per 100) of scattering, capture, charged particle, fission."""
    rows = []
    for nuc in ("U-235", "B-10", "Au-197", "U-238", "Al-27", "H-1", "O-16"):
        s = inp.xs(nuc, "sigma_s_free")
        f = inp.xs(nuc, "sigma_f") if inp.has(nuc, "sigma_f") else 0.0
        g = inp.xs(nuc, "sigma_g")
        a = inp.xs(nuc, "sigma_a") if inp.has(nuc, "sigma_a") else g + f
        ch = max(a - g - f, 0.0) if nuc == "B-10" else 0.0
        t = s + g + f + ch
        rows.append((nuc, 100 * s / t, 100 * g / t, 100 * ch / t, 100 * f / t))
    return rows


def water_path():
    """Path length to 1 eV in water: constant cross sections against the
    energy-dependent elastic data of H-1 and O-16 (Chapter 8 group set)."""
    d = data.nuclear()["endf_ch08"]
    b = np.array(d["group_bounds_eV"], float)
    h = np.array(d["nuclides"]["H-1"]["elastic_b"], float)
    o = np.array(d["nuclides"]["O-16"]["elastic_b"], float)
    n_w = m.number_density(float(inp.reg("materials06.water_density_20C")),
                           2 * inp.atomic_weight("H") + inp.atomic_weight("O"))
    xh, xo = m.xi(inp.awr_of("H-1")), m.xi(inp.awr_of("O-16"))
    power = n_w * m.BARN * (2 * xh * h + xo * o)
    const = n_w * m.BARN * (2 * xh * inp.xs("H-1", "sigma_s_free")
                            + xo * inp.xs("O-16", "sigma_s_free"))
    path = path_hi = 0.0
    for i in range(len(h)):
        lo, hi = max(b[i], 1.0), min(b[i + 1], E1)
        if hi > lo:
            s = math.log(hi / lo) / power[i]
            path += s
            path_hi += s if lo >= 0.99e5 else 0.0
    h2, o2 = at_source(b, h), at_source(b, o)
    ell = 1.0 / (n_w * m.BARN * (2 * h2 + o2))
    return math.log(E1 / 1.0) / const, path, path_hi, h2, ell


def at_source(b, v):
    """Cross section at the source energy of 2 MeV. The table holds averages
    over intervals and 2 MeV is an edge of two of them (1.995 MeV): take their mean
    (H-1: 2.92 b; the evaluated value at 2 MeV is 2.90 b)."""
    i = int(np.argmin(np.abs(b - E1)))
    assert abs(b[i] / E1 - 1.0) < 0.01
    return 0.5 * (v[i - 1] + v[i])


def water_path_mc(n=200000, seed=61):
    """The same path by following neutrons: first flight included, stop when
    the energy first falls below 1 eV. Returns mean and standard error (cm)."""
    d = data.nuclear()["endf_ch08"]
    b = np.array(d["group_bounds_eV"], float)
    h = np.array(d["nuclides"]["H-1"]["elastic_b"], float)
    o = np.array(d["nuclides"]["O-16"]["elastic_b"], float)
    n_w = m.number_density(float(inp.reg("materials06.water_density_20C")),
                           2 * inp.atomic_weight("H") + inp.atomic_weight("O"))
    rng = np.random.default_rng(seed)
    ao = m.alpha(inp.awr_of("O-16"))
    e = np.full(n, E1)
    path = np.zeros(n)
    live = np.arange(n)
    first = True
    while live.size:
        i = np.clip(np.searchsorted(b, e[live], side="right") - 1, 0,
                    len(h) - 1)
        sh, so = 2 * h[i], o[i]
        if first:                               # first flight, from 2 MeV
            sh = np.full(n, 2 * at_source(b, h))
            so = np.full(n, at_source(b, o))
            first = False
        path[live] += rng.exponential(1.0, live.size) / (
            n_w * m.BARN * (sh + so))
        low = np.where(rng.random(live.size) < sh / (sh + so), 0.0, ao)
        e[live] *= low + (1.0 - low) * rng.random(live.size)
        live = live[e[live] >= 1.0]
    return path.mean(), path.std() / math.sqrt(n)


# [start: dip]
def dip():
    """Relative flux through the 6.67 eV level of U-238 (293.6 K) in the
    narrow-resonance form, for the backgrounds of the meat and the cell."""
    r = inp.resonances("U-238")
    e = np.linspace(6.0, 7.4, 1401)
    cap, tot = m.doppler_capture_total(e, r["rows"], r["awr"], r["spin"],
                                       293.6, r["radius_fm"])
    sp = 4.0 * math.pi * r["radius_fm"] ** 2 / 100.0
    import we4_meat
    w4 = we4_meat.solve()
    flux = {k: (sp + sb) / (tot + sb)
            for k, sb in (("cell", w4["sb_cell"]), ("meat", w4["sb_meat"]))}
    return e, cap, flux
# [end: dip]


def main():
    r = Report()
    tr = staircase(7)
    n_w, n_g = len(tr["water"]) - 1, len(tr["graphite"]) - 1
    for med in ("water", "graphite"):
        write_csv(f"diagrams/data/ch06-staircase-{med}.csv", ["n", "E"],
                  [[i, x] for i, x in enumerate(tr[med])], ".6g")
    r.line("One sampled history each, 2 MeV to below 0.025 eV (seed 7)")
    r.kv("collisions, water", n_w, "d")
    r.kv("collisions, graphite", n_g, "d")
    r.line()

    rows = shares()
    r.line("Outcome of 100 collisions at 2200 m/s (free-atom scattering)")
    r.table(["nuclide", "scatter", "capture", "charged", "fission"],
            [list(x) for x in rows], ["s", ".1f", ".1f", ".1f", ".1f"])
    write_csv("diagrams/data/ch06-shares.csv",
              ["i", "scatter", "capture", "charged", "fission"],
              [[len(rows) - 1 - i] + list(x[1:]) for i, x in enumerate(rows)], ".4g")
    r.line()

    const, path, hi, sh, ell = water_path()
    r.line("Path length of a neutron in water (20 C) from 2 MeV to 1 eV")
    r.kv("with the 1 eV cross sections everywhere", const, ".1f", "cm")
    r.kv("with H-1 and O-16 elastic data(E)", path, ".1f", "cm")
    r.kv("  of which above 0.1 MeV", hi, ".1f", "cm")
    r.kv("sigma_s of H-1 at 2 MeV (mean of two intervals)", sh, ".2f", "b")
    r.kv("mean free path there", ell, ".1f", "cm")
    r.kv("first flight + slowing-down path", ell + path, ".1f", "cm")
    mc, se = water_path_mc()
    r.kv("Monte Carlo, 200000 neutrons", mc, ".1f", "cm")
    r.kv("  its standard error", se, ".2f", "cm")
    r.line()

    e, cap, flux = dip()
    i = int(np.argmax(cap))
    r.line("Flux at the 6.67 eV peak of U-238, relative to the flux outside")
    r.kv("peak capture at 293.6 K", cap[i], ".0f", "b")
    r.kv("cell background", 100 * flux["cell"][i], ".1f", "%")
    r.kv("meat background", 100 * flux["meat"][i], ".2f", "%")
    write_csv("diagrams/data/ch06-dip.csv", ["E", "cap", "cell", "meat"],
              [[a, b / cap.max(), c, d] for a, b, c, d in
               zip(e[::4], cap[::4], flux["cell"][::4], flux["meat"][::4])], ".5g")
    r.line()

    # spectrum of the in-core teaching position behind 1 mm of cadmium
    t_k, eg, _ = lsp.solve()
    p = inp.position("in-core")
    s = lsp.spectrum(p, eg, t_k)
    eg2 = eg[(eg > 1e-3) & (eg < 1e3)]
    tot = s["total"][(eg > 1e-3) & (eg < 1e3)]
    n_cd = m.number_density(inp.density("Cd"), inp.atomic_weight("Cd"))
    tau = n_cd * lcd.sigma_t_cd(eg2) * m.BARN * 0.1
    tr_iso = m.transmission_isotropic(tau)
    write_csv("diagrams/data/ch06-cdcut.csv", ["E", "bare", "cut"],
              [[a, a * b / p["phi_th"], max(a * b * c / p["phi_th"], 1e-9)]
               for a, b, c in zip(eg2[::8], tot[::8], tr_iso[::8])], ".5g")
    lo = eg2 < 0.5
    r.line("In-core teaching spectrum behind 1 mm Cd (isotropic, first flight)")
    r.kv("flux below 0.5 eV that gets through",
         100 * m.trapz((tot * tr_iso)[lo], eg2[lo]) / m.trapz(tot[lo], eg2[lo]), ".1f", "%")
    h = (eg2 >= 0.5) & (eg2 < 100)
    r.kv("flux 0.5 eV to 100 eV that gets through",
         100 * m.trapz((tot * tr_iso)[h], eg2[h]) / m.trapz(tot[h], eg2[h]), ".1f", "%")
    r.save("companion/ch06/expected/figs_v5.txt")


if __name__ == "__main__":
    main()
