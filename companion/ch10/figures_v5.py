"""Data of the lesson figures added in the readability rewrite (v5).

Nothing new is modelled here: every curve comes from the functions that the
lessons and the worked examples already use. One CSV per figure, and the few
numbers that the text reads from the figures in expected/figures_v5.txt.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import (bz2, data, fuel, fuel_area, graphite, hrr_solve, model,
                    position_area, refl_width, trap_radius_one_position,
                    water, beryllium)
from one_group_trap import one_group
from slabcase import mats, thickness, test_halfwidth
from we3_trap import graphite_faces_solve
import burned_ring
from homayoun.report import Report, write_csv

OUT = "diagrams/data/ch10-{}.csv"


def thin(rows, step):
    """Every step-th row, keeping the last one."""
    out = rows[::step]
    if rows and out[-1] is not rows[-1]:
        out = out + [rows[-1]]
    return out


def onetwo(r):
    """Radial flux of the equivalent cylinder in one and in two groups."""
    rt = trap_radius_one_position()
    f, w = fuel("bu0"), water()
    two, _ = hrr_solve(rt)
    f1 = one_group(f, model.kinf(f) * f.Sa2)
    w1 = one_group(w)
    one = model.fd_solve(model.hrr_regions(f1, w1, w1, rt, fuel_area(),
                                           refl_width()),
                         "cyl", 0.1, bz2(), "zero", data.reg("ch10.tol_k"))
    m = two.region == 1
    a1, a2 = one.average(one.phi1, m), two.average(two.phi2, m)
    rows = [[x, p / a1, q / a2] for x, p, q in zip(two.x, one.phi1, two.phi2)
            if x < 36]
    write_csv(OUT.format("onetwo"), ["r", "one", "two"], thin(rows, 2))
    r.kv("one-group, centre / fuel average", one.phi1[0] / a1, ".3f")
    r.kv("two-group, centre / fuel average", two.phi2[0] / a2, ".3f")


def lengths(r):
    """Slowing-down and thermal diffusion lengths of the four media."""
    rows = []
    for i, m in enumerate((fuel("bu0"), water(), beryllium(), graphite()), 1):
        l1, l2, m2 = model.lengths(m)
        rows.append([i, math.sqrt(l1), math.sqrt(l2)])
        r.line(f"{m.name:10s} L1 {math.sqrt(l1):6.2f}  L2 {math.sqrt(l2):6.2f}"
               f"  M {math.sqrt(m2):6.2f} cm  phi2/phi1(inf)"
               f" {model.spectral_ratio_inf(m):8.3f}")
    write_csv(OUT.format("lengths"), ["i", "L1", "L2"], rows)


def detk(r):
    """Determinant of the bare-core system against k, for three bucklings."""
    f = fuel("bu0")
    cases = [0.0, model.cylinder_buckling(22.72, 76.0),
             model.cylinder_buckling(15.0, 76.0)]
    rows = []
    for k in np.linspace(0.5, 2.0, 151):
        row = [k]
        for b2 in cases:
            det = ((f.Sr1 + f.D1 * b2 - f.nSf1 / k) * (f.Sa2 + f.D2 * b2)
                   - f.nSf2 * f.S12 / k)
            row.append(1e3 * det)
        rows.append(row)
    write_csv(OUT.format("detk"), ["k", "inf", "core", "small"], rows)
    r.line("roots of det(k): " + ", ".join(f"{model.k_bare(f, b):.4f}"
                                           for b in cases))


def modes(r):
    """The two spatial modes of the fuel at k = 1, each with phi1 = 1 where
    it is largest: cosine, and the transient that grows to the surface."""
    f, _ = mats()
    a = test_halfwidth()
    mu2, nu2 = model.bucklings(f, 1.0)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    sm, sn = model.coupling(f, mu2), model.coupling(f, -nu2)
    rows = []
    for x in np.linspace(0, a, 121):
        c = math.cos(mu * x)
        h = math.cosh(nu * x) / math.cosh(nu * a)
        rows.append([x, c, sm * c, h, sn * h])
    write_csv(OUT.format("modes"), ["x", "c1", "c2", "h1", "h2"], rows)
    r.line(f"modes at k = 1: mu {mu:.4f}, nu {nu:.4f}, s_mu {sm:.4f},"
           f" s_nu {sn:.3f}, 1/nu {1 / nu:.2f} cm")


def crossterm(r):
    """k of a bare cylinder (H_ext = 76 cm) with three formulas."""
    f = fuel("bu0")
    l2 = model.lengths(f)[1]
    rows = []
    for rad in np.linspace(9, 60, 103):
        b2 = model.cylinder_buckling(rad, 76.0)
        k2, km = model.k_bare(f, b2), model.k_modified_one_group(f, b2)
        rows.append([rad, k2, km, model.kinf(f) / (1 + l2 * b2)])
    write_csv(OUT.format("crossterm"), ["r", "k2", "km", "k1"], rows)


def iteration(r):
    """|k_n - k| of the source iteration for three cores."""
    f, w = fuel("bu0"), water()
    tol = 1e-13
    cores = [[(f, 22.72)], [(w, trap_radius_one_position()),
                            (f, 22.72 - trap_radius_one_position()),
                            (w, refl_width())], [(f, 45.44)]]
    hist = []
    for c in cores:
        s = model.fd_solve(c, "cyl", 0.1, bz2(), "zero", tol)
        hist.append([abs(k - s.k) for k in s.k_history[1:]])
    rows = []
    for n in range(40):
        rows.append([n + 1] + [h[n] if n < len(h) and h[n] > 1e-10 else "nan"
                               for h in hist])
    write_csv(OUT.format("iteration"), ["n", "bare", "trap", "large"], rows)
    for name, h in zip(("bare", "trap+reflector", "large bare"), hist):
        r.line(f"{name}: error ratio of steps 9 to 10 {h[9] / h[8]:.3f}")


def reflector_parts(r):
    """Thermal flux in a deep water reflector for phi1(0) = 1 and four
    amplitudes of its own exponential: 0, the slab, no thermal flux at the
    face, and no net thermal current at the face ("still")."""
    _, refl = mats()
    w = refl["water"]
    k1, k2, sr = model.reflector_params(w)
    f, _ = mats()
    amp = model.slab_amplitudes(f, w, test_halfwidth(), thickness(),
                                model.slab_k(f, w, test_halfwidth(),
                                             thickness()))
    g = amp["G"] / amp["F"]
    rows = []
    for y in np.linspace(0, 20, 201):
        e1, e2 = math.exp(-k1 * y), math.exp(-k2 * y)
        rows.append([y, e1, sr * e1, sr * (e1 - e2), sr * e1 + g * e2,
                     sr * (e1 - k1 / k2 * e2)])
    write_csv(OUT.format("reflector-parts"),
              ["y", "f1", "forced", "black", "slab", "still"], rows)
    b = np.array(rows)
    r.line(f"s_r {sr:.4f}; G/F in the slab {g:.4f}; thermal flux at the face"
           f" {sr + g:.4f}")
    i = int(np.argmax(b[:, 3]))
    r.line(f"face with zero thermal flux: maximum {b[i, 3]:.3f} at"
           f" {b[i, 0]:.1f} cm")


def peak(r):
    """Own and forced parts of the thermal flux in water and in graphite."""
    f, refl = mats()
    a, t = test_halfwidth(), thickness()
    out = {}
    for name in ("water", "graphite"):
        m = refl[name]
        k = model.slab_k(f, m, a, t)
        am = model.slab_amplitudes(f, m, a, t, k)
        k1, k2, sr = model.reflector_params(m)
        y = np.linspace(0, 24.3, 163)
        e1 = np.sinh(k1 * (t - y)) / math.cosh(k1 * t)
        e2 = np.sinh(k2 * (t - y)) / math.cosh(k2 * t)
        out[name] = (y, sr * am["F"] * e1, am["G"] * e2)
    y = out["water"][0]
    rows = [[y[i]] + [v for n in ("water", "graphite")
                      for v in (out[n][1][i], out[n][2][i],
                                out[n][1][i] + out[n][2][i])]
            for i in range(len(y))]
    write_csv(OUT.format("peak"), ["y", "wf", "wo", "w", "gf", "go", "g"],
              rows)


def detroot(r):
    """Determinant of the reduced system against the half-thickness."""
    f, refl = mats()
    w, t = refl["water"], thickness()
    rows = [[a, 1e3 * model.slab_reduced_det(f, w, a, t)]
            for a in np.linspace(3, 9, 61)]
    write_csv(OUT.format("detroot"), ["a", "d"], rows)
    grid = np.linspace(1.0, 45.0, 881)
    d = [model.slab_det(f, w, a, t) for a in grid]
    roots = [brentq(lambda a: model.slab_det(f, w, a, t), grid[i], grid[i + 1])
             for i in range(len(grid) - 1) if d[i] * d[i + 1] < 0]
    r.line("water-reflected slab, roots of the determinant at k = 1: "
           + ", ".join(f"{a:.2f}" for a in roots) + " cm")
    mu = math.sqrt(model.bucklings(f, 1.0)[0])
    for a in roots:
        x = np.linspace(0.0, a, 400)
        p1 = model.slab_fluxes(f, w, a, t, x, 1.0)[0]
        r.line(f"  a = {a:5.2f} cm: mu a {mu * a:.3f}, lowest fast flux in"
               f" the fuel {p1.min() / p1[0]:+.3f} of the centre")


def savings_def(r):
    """One-group reflected slab at k = 1 and its cosine continued to zero."""
    f, refl = mats()
    w, t = refl["water"], thickness()
    b = math.sqrt((model.kinf(f) - 1) / model.lengths(f)[2])
    lr = math.sqrt(w.D2 / w.Sa2)
    d = model.one_group_savings(f.D2, w.D2, lr, b, t)
    bare = math.pi / (2 * b)
    a = bare - d
    rows = []
    for x in np.linspace(0, 30, 301):
        real = (math.cos(b * x) if x <= a else math.cos(b * a)
                * math.sinh((a + t - x) / lr) / math.sinh(t / lr))
        rows.append([x, real, math.cos(b * x) if a <= x <= bare + 0.05
                     else "nan"])
    write_csv(OUT.format("savings-def"), ["x", "real", "bare"], rows)
    r.line(f"one-group slab: bare {bare:.2f}, reflected {a:.2f}, savings"
           f" {d:.2f} cm;")
    r.line(f"  flux at the face {math.cos(b * a):.3f} of the centre")

    def gap(x):
        return (model.one_group_savings(f.D2, w.D2, lr, b, x)
                - model.slab_savings_two_group(f, w, x))
    r.line(f"  water: one-group savings above two-group ones for T <"
           f" {brentq(gap, 2.0, 5.0):.2f} cm")
    r.line(f"  water, T = 1 cm: two-group savings"
           f" {model.slab_savings_two_group(f, w, 1.0):.2f} cm")
    r.line(f"  D of fuel / D of water: fast {f.D1 / w.D1:.2f},"
           f" thermal {f.D2 / w.D2:.2f}")


def materials_gain(r):
    """Reactivity gain of the 15 cm slab against reflector thickness."""
    f, refl = mats()
    a = test_halfwidth()
    mu2 = (math.pi / (2 * a)) ** 2
    k0 = model.k_bare(f, mu2)
    rows = []
    for t in np.concatenate([np.linspace(0.5, 10, 20),
                             np.linspace(11, 40, 30)]):
        rows.append([t] + [1e2 * model.reactivity(
            model.slab_k(f, refl[n], a, float(t)), k0)
            for n in ("water", "graphite", "Be")])
    write_csv(OUT.format("materials-gain"), ["t", "w", "g", "b"], rows)
    r.line(f"bare slab 15 cm: k = {k0:.5f}")


def bessel(r):
    from scipy.special import i0, k0
    rows = [[x, math.cosh(x), i0(x), math.exp(-x), k0(x)]
            for x in np.linspace(0.05, 3, 119)]
    write_csv(OUT.format("bessel"), ["x", "cosh", "I0", "exp", "K0"], rows)


def layers(r):
    """The paper core built in four steps: both fluxes, fuel average of
    phi2 = 1 in every step."""
    f, w = fuel("bu0"), water()
    r26 = math.sqrt(26 * position_area() / math.pi)
    tol = data.reg("ch10.tol_k")
    rt = trap_radius_one_position()
    sols = [(model.fd_solve([(f, r26)], "cyl", 0.1, bz2(), "zero", tol), 0),
            (model.fd_solve([(f, r26), (w, refl_width())], "cyl", 0.1, bz2(),
                            "zero", tol), 0),
            (hrr_solve(rt)[0], 1), (graphite_faces_solve(rt)[0], 1)]
    r.line("layers: centre, highest water value of phi2 outside the fuel")
    for i, (s, fi) in enumerate(sols, 1):
        avg = s.average(s.phi2, s.region == fi)
        rows = [[x, p / avg, q / avg] for x, p, q in zip(s.x, s.phi1, s.phi2)
                if x < 45]
        write_csv(OUT.format(f"layer{i}"), ["r", "f1", "f2"], thin(rows, 2))
        outer = s.x > r26
        hi = max(s.phi2[outer]) / avg if outer.any() else float("nan")
        r.line(f"  step {i}: k {s.k:.5f}, centre phi1 {s.phi1[0] / avg:.3f},"
               f" phi2 {s.phi2[0] / avg:.3f}, reflector peak {hi:.3f}")


def power(r):
    """Radial power density in the fuel, average = 1."""
    rt = trap_radius_one_position()
    cases = {}
    s, _ = hrr_solve(rt)
    m = s.region == 1
    q = s.source()
    cases["trap"] = (s.x[m], q[m] / s.average(q, m))
    s0, _ = hrr_solve(0.0)
    m0 = s0.region == 0
    q0 = s0.source()
    cases["notrap"] = (s0.x[m0], q0[m0] / s0.average(q0, m0))
    for name, (x, y) in cases.items():
        write_csv(OUT.format(f"power-{name}"), ["r", "q"],
                  thin([[a, b] for a, b in zip(x, y)], 2))
        r.line(f"power {name}: inner {y[0]:.3f}, min {y.min():.3f}"
               f" at {x[np.argmin(y)]:.1f} cm, outer {y[-1]:.3f}")
    # the ring of burned fuel beside the trap (lesson g-power)
    lo, hi = fuel("bu10"), fuel("bu48")
    a_in = data.reg("ch10.burned_ring_positions") * position_area()
    r1 = math.sqrt(rt ** 2 + a_in / math.pi)
    r2 = math.sqrt(rt ** 2 + fuel_area() / math.pi)
    s = model.fd_solve([(water(), rt), (hi, r1 - rt), (lo, r2 - r1),
                        (water(), refl_width())], "cyl", 0.1, bz2(), "zero",
                       data.reg("ch10.tol_k"))
    q = s.source()
    m = (s.region == 1) | (s.region == 2)
    avg = s.average(q, m)
    rows = [[a, b / avg] for a, b in zip(s.x[m], q[m])]
    cut = [x[0] < r1 for x in rows].count(True)
    write_csv(OUT.format("power-ring"), ["r", "q"],
              thin(rows[:cut], 2) + thin(rows[cut:], 2))
    r.line(f"burned ring: inner {rows[0][1]:.3f}, ring edge r {r1:.2f} cm,"
           f" first fresh cell {rows[cut][1]:.3f}")


def be_n2n(r):
    """Beryllium slab reflector with its net fast absorption set to zero:
    how much of its advantage over water comes from (n,2n)."""
    f, b = model.with_transverse(fuel("bu0"), bz2()), bz2()
    a, t = data.reg("ch10.slab_test_halfwidth_cm"), refl_width()
    kw = model.slab_k(f, model.with_transverse(water(), b), a, t)
    for label, sa1 in (("published", None), ("Sa1 = 0", 0.0)):
        m = beryllium() if sa1 is None else model.replace(beryllium(), Sa1=sa1)
        k = model.slab_k(f, model.with_transverse(m, b), a, t)
        r.line(f"Be {t:.1f} cm, {label}: k {k:.5f}, over water "
               f"{1e5 * model.reactivity(k, kw):+.0f} pcm")


def main():
    r = Report()
    for fn in (onetwo, lengths, detk, modes, crossterm, iteration,
               reflector_parts, peak, detroot, savings_def, materials_gain,
               bessel, layers, power, be_n2n):
        fn(r)
    r.save("companion/ch10/expected/figures_v5.txt")


if __name__ == "__main__":
    main()
