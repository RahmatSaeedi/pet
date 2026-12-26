"""Numbers behind the sentences that say what the results mean (v5, round 2).

Nothing new is modelled: the same slab, the same equivalent cylinder and the
same constants, asked the questions that the two reviews of the rewritten
chapter raised. One file, expected/lesson_w.txt, in lettered parts:

    A  three published calculations of one core against the model
    B  k of the fresh core: three laboratories, ANL's Monte Carlo, the model
    C  thermal flux in graphite of three thicknesses and in water
    D  why thick graphite beats water: fast albedo or low absorption?
    E  how much the graphite results depend on its Sigma_12
    F  a strong absorber in the trap: direction of the thermal current
    G  which fuel feeds the trap with fast neutrons
    H  how narrow the power peak beside the trap is
    I  inputs that the lessons print for a hand calculation
    J  slab and trap beside a face without net thermal current
    K  the water gap with one reference, fuel 20 cm from the face
    L  axial buckling ten per cent larger; cross term with a reflector
    M  currents at the face, and where the fast neutrons that enter 24.3 cm
       of graphite end
    N  the benchmark's own burnup map, as rings of equal burnup, instead of
       a uniform burnup
"""
from __future__ import annotations

import dataclasses
import math

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import i0, i1

from common import (bz2, data, fuel, fuel_area, graphite, hrr_solve, model,
                    position_area, refl_width, trap_radius_one_position,
                    water)
from slabcase import mats, test_halfwidth, thickness
import lessons_v
import one_group_trap
from homayoun.report import Report, write_csv

TOL = "ch10.tol_k"


# [start: labs]
def labs():
    """(name, groups, fuel average, trap average, trap centre, phi_f/phi_2)"""
    a = data.reg("hrr_anl.flux_leu_bol")
    e = data.reg("hrr_benchmark_labs.eir_flux_leu_bol")
    c = data.reg("hrr_benchmark_labs.cnea_flux_leu_bol")
    return [("ANL", 3, a[3], a[4], a[5], a[2] / a[3]),
            ("EIR", 5, e[2], e[5], e[7], e[0] / e[2]),
            ("CNEA", 3, c[3], c[4], c[5], c[2] / c[3])]
# [end: labs]


def part_a(r):
    _, mean, interp, _ = lessons_v.state()
    rows = []
    for name, g, f, t, c, s in labs():
        rows.append([name, g, f, t, c, t / f, c / f, c / t, s])
    r.line("A. Three published x-y diffusion calculations, LEU, BOL, 10 MW;")
    r.line("   thermal group, axial averages, n/cm2/s")
    r.table(["lab", "groups", "fuel avg", "trap avg", "centre"],
            [x[:5] for x in rows], ["s", "d", ".4e", ".4e", ".4e"])
    tab = [[x[0]] + x[5:] for x in rows]
    tab.append([f"model {mean:.1f} %", interp[0], interp[1],
                interp[1] / interp[0], interp[2]])
    r.table(["", "trap/fuel", "centre/fuel", "centre/trap", "phi_f/phi_2"],
            tab, ["s", ".3f", ".3f", ".3f", ".3f"])
    cen = [x[6] for x in rows]
    for x in rows:
        r.line(f"   model over {x[0]:4s}: centre {100 * (interp[1] / x[6] - 1):+.1f} %,"
               f" trap average {100 * (interp[0] / x[5] - 1):+.1f} %")
    r.line(f"   largest over smallest published centre ratio"
           f" {100 * (max(cen) / min(cen) - 1):.1f} %")
    f = [x[2] for x in rows]
    c = [x[4] for x in rows]
    r.line(f"   ANL over EIR: fuel flux {100 * (f[0] / f[1] - 1):+.1f} %,"
           f" trap centre {100 * (c[0] / c[1] - 1):+.1f} %")
    r.line()


def part_b(r):
    ks = data.reg("hrr_benchmark_labs.keff_leu_fresh")
    mc = data.reg("hrr_benchmark_labs.anl_monte_carlo_leu_fresh")
    k = hrr_solve(trap_radius_one_position())[1]["k"]
    r.line("B. Fresh core, k")
    for n, v in zip(("ANL", "EIR", "CNEA"), ks):
        r.line(f"   {n:5s} {v:.5f}   model - it: {1e5 * model.reactivity(k, v):+.0f} pcm")
    r.line(f"   model {k:.5f};  ANL Monte Carlo {mc[0]} +- {mc[1]}")
    r.line(f"   spread of the three: {1e5 * model.reactivity(max(ks), min(ks)):.0f} pcm")
    be = data.reg("hrr_benchmark_labs.eir_be_leu_eol")
    r.line(f"   EIR, EOL, Be for graphite: k {be[0]:.4f} -> {be[1]:.4f}"
           f" ({1e5 * model.reactivity(be[1], be[0]):+.0f} pcm),")
    r.line(f"   trap centre {100 * (be[3] / be[2] - 1):+.1f} %")
    r.line()


def part_c(r):
    f, refl = mats()
    a = test_halfwidth()
    r.line("C. Thermal flux in the reflector of the slab a = 15 cm,")
    r.line("   relative to its value on the face")
    at = (5, 10, 15, 20, 30, 40)
    rows, curves = [], {}
    for name, t in (("water", 24.3), ("graphite", 24.3), ("graphite", 60.0),
                    ("graphite", 100.0)):
        m = refl[name]
        k = model.slab_k(f, m, a, t)
        y = np.linspace(0, t, int(round(t / 0.01)) + 1)
        p2 = model.slab_fluxes(f, m, a, t, a + y + 1e-12, k)[1]
        p2 = p2 / p2[0]
        i = int(np.argmax(p2))
        rows.append([f"{name} {t:.1f}", k, y[i], p2[i]]
                    + [float(np.interp(v, y, p2)) if v <= t else "-"
                       for v in at])
        curves[(name, t)] = (y, p2)
    r.table(["reflector", "k", "y max", "max"] + [f"{v} cm" for v in at],
            rows, ["s", ".4f", ".1f", ".3f"] + [".2f"] * len(at))
    y, p = curves[("graphite", 100.0)]
    top = p.max()
    flat = y[p > 0.9 * top]
    r.line(f"   graphite 100 cm: within 10 % of its maximum from"
           f" {flat[0]:.1f} to {flat[-1]:.1f} cm")
    yy = np.linspace(0, 40, 161)
    write_csv("diagrams/data/ch10-graphite-thick.csv", ["y", "thin", "thick"],
              [[v, float(np.interp(v, *curves[("graphite", 24.3)]))
                if v <= 24.3 else "nan", float(np.interp(v, y, p))]
               for v in yy])
    r.line()


def part_d(r):
    f, refl = mats()
    a, t, b = test_halfwidth(), thickness(), bz2()
    kw = model.slab_k(f, refl["water"], a, t)
    g2 = model.with_transverse(model.replace(graphite(), Sa2=water().Sa2), b)
    r.line(f"D. Graphite {t:.1f} cm over water {t:.1f} cm, slab a = 15 cm")
    for lab, m in (("as it is", refl["graphite"]),
                   ("with the Sigma_a2 of water", g2)):
        k = model.slab_k(f, m, a, t)
        r.line(f"   graphite {lab}: {1e5 * model.reactivity(k, kw):+.0f} pcm")
    r.line()


def part_e(r):
    f, refl = mats()
    t, b = thickness(), bz2()
    w = refl["water"]
    r.line("E. Graphite with other values of Sigma_12 (savings at"
           f" {t:.1f} cm; thickness")
    r.line("   at which its savings overtake those of water)")
    rows = []
    for s12 in (2.216e-3, 3.8e-3, data.reg("hrr_xs2g.graphite")[4]):
        g = model.with_transverse(model.replace(graphite(), S12=s12), b)
        ts = np.linspace(2, 24, 45)

        def d(x):
            return (model.slab_savings_two_group(f, g, x)
                    - model.slab_savings_two_group(f, w, x))
        v = [d(x) for x in ts]
        cross = [brentq(d, ts[i], ts[i + 1]) for i in range(len(ts) - 1)
                 if v[i] * v[i + 1] < 0]
        rows.append([s12, math.sqrt(model.lengths(
            model.replace(graphite(), S12=s12))[0]),
            model.slab_savings_two_group(f, g, t), cross[0] if cross else "-"])
    r.table(["S12 1/cm", "L1 cm", "savings cm", "crossing cm"], rows,
            [".3e", ".1f", ".2f", ".1f"])
    r.line()


def trap_currents(dsa: float) -> dict:
    """Thermal balance of the trap with an added absorption (per unit power)."""
    rt = trap_radius_one_position()
    tr = model.with_extra_absorption(water(), dsa)
    sol, _ = hrr_solve(rt, trap=tr)
    t = sol.region == 0
    p = sol.total_source()
    i1 = float(np.sum(sol.phi1[t] * sol.vol[t])) / p
    i2 = float(np.sum(sol.phi2[t] * sol.vol[t])) / p
    born = tr.S12 * i1
    loss = (tr.Sa2 + tr.D2 * bz2()) * i2
    return dict(born=born, target=dsa * i2, out=born - loss)


def part_f(r):
    base = trap_currents(0.0)
    r.line("F. Strong absorber in the benchmark trap, constant power")
    r.line("   rates relative to the thermal neutrons born in the empty trap")
    rows = []
    for d in (0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0, 10.0):
        s = trap_currents(d)
        rows.append([d] + [s[k] / base["born"] for k in ("born", "target", "out")])
    r.table(["dSa2 1/cm", "born", "in targets", "net out"], rows,
            [".2f", ".3f", ".3f", "+.3f"])
    z = brentq(lambda d: trap_currents(d)["out"], 0.05, 1.0, xtol=1e-4)
    r.line(f"   net thermal current at the face changes sign at {z:.2f} 1/cm")
    r.line()


def response(regions, sol, source_mask):
    """Fast flux of the fission neutrons of source_mask alone (the given
    solution supplies the source), as volume integral over region 0."""
    mats_ = [m for m, _ in regions]
    m_of = [mats_[i] for i in sol.region]
    d1 = np.array([m.D1 for m in m_of])
    r1 = np.array([m.Sr1 + m.D1 * bz2() for m in m_of])
    op, vol = model._operator(d1, r1, sol.edges, "cyl", "zero")
    q = sol.source() * vol * source_mask / sol.k
    return solve_banded((1, 1), op, q)


def part_g(r):
    lo, hi = fuel("bu10"), fuel("bu48")
    rt = trap_radius_one_position()
    a_in = data.reg("ch10.burned_ring_positions") * position_area()
    r1 = math.sqrt(rt ** 2 + a_in / math.pi)
    r2 = math.sqrt(rt ** 2 + fuel_area() / math.pi)
    r.line("G. Six positions beside the trap (ring), 10 % burned core, and the")
    r.line("   same core with 48 % burned fuel in the ring; constant power")
    keep, rows = [], []
    for name, inner in (("ring 9.94 %", lo), ("ring 48.36 %", hi)):
        regions = [(water(), rt), (inner, r1 - rt), (lo, r2 - r1),
                   (water(), refl_width())]
        s = model.fd_solve(regions, "cyl", 0.1, bz2(), "zero", data.reg(TOL))
        p = s.total_source()
        ring = s.region == 1
        q = s.source() * s.vol
        t = s.region == 0
        part = response(regions, s, ring.astype(float))
        full = s.phi1
        v = s.vol[t]
        share = float(np.sum(part[t] * v) / np.sum(full[t] * v))
        edge2 = model.edge_value(s, s.phi2, int(np.sum(t)) - 1, water().D2,
                                 inner.D2) / p
        keep.append((float(q[ring].sum() / q.sum()),
                     s.average(s.phi1, t) / p, edge2, s.phi2[0] / p))
        rows.append([name, keep[-1][0], share]
                    + [keep[-1][i] / keep[0][i] for i in (0, 1, 2, 3)])
    r.table(["", "share P", "share F", "P ring", "F1 trap", "F2 face",
             "F2 ctr"], rows,
            ["s", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line("   share P: of the ring in the core power; share F: of the fast")
    r.line("   flux in the trap that comes from fissions in the ring; the other")
    r.line("   columns (ring power, fast flux of the trap, thermal flux at the")
    r.line("   face and at the centre) are relative to the first row")
    r.line()


def part_h(r):
    s, _ = hrr_solve(trap_radius_one_position())
    m = s.region == 1
    q = s.source()
    avg = s.average(q, m)
    rt = trap_radius_one_position()
    r1 = math.sqrt(rt ** 2 + data.reg("ch10.burned_ring_positions")
                   * position_area() / math.pi)
    r.line("H. Power density beside the trap over the fuel average, fresh fuel")
    r.line(f"   first cell, 0.1 cm ............ {q[m][0] / avg:.2f}")
    for w in (1.0, 2.0, 4.0):
        x = m & (s.x < rt + w)
        r.line(f"   mean of the first {w:.0f} cm ........ {s.average(q, x) / avg:.2f}")
    x = m & (s.x < r1)
    r.line(f"   mean of the six positions ..... {s.average(q, x) / avg:.2f}"
           f"  (r to {r1:.2f} cm)")
    r.line()


def part_i(r):
    f, refl = mats()
    w, t, a = refl["water"], thickness(), test_halfwidth()
    r.line("I. Inputs for hand calculations")
    r.line(f"   fuel with axial leakage: k_inf {model.kinf(f):.4f}, M^2"
           f" {model.lengths(f)[2]:.2f} cm^2,"
           f" B {math.sqrt((model.kinf(f) - 1) / model.lengths(f)[2]):.4f} 1/cm")
    b2 = data.reg("hrr.anl_buckling_cm2")
    l1, l2, _ = model.lengths(fuel("bu0"))
    r.line(f"   benchmark buckling {b2:.4e}: L1^2 B^2 {l1 * b2:.4f},"
           f" L2^2 B^2 {l2 * b2:.5f}")
    r.line(f"   leakage fraction: fast {l1 * b2 / (1 + l1 * b2):.3f},"
           f" thermal {l2 * b2 / (1 + l2 * b2):.4f}")
    rows = []
    for k in (1.25, 1.28):
        mu2, nu2 = model.bucklings(f, k)
        rows.append([k, math.sqrt(mu2), math.sqrt(nu2), model.coupling(f, mu2),
                     model.coupling(f, -nu2), model.slab_reduced_det(f, w, a, t, k)])
    r.table(["k", "mu", "nu", "s_mu", "s_nu", "det"], rows,
            [".2f", ".4f", ".4f", ".4f", ".3f", "+.5f"])
    k1, k2 = (x[0] for x in rows)
    d1, d2 = (x[5] for x in rows)
    r.line(f"   straight line through the two: k"
           f" {k1 - d1 * (k2 - k1) / (d2 - d1):.4f}")
    k = model.slab_k(f, w, a, t)
    am = model.slab_amplitudes(f, w, a, t, k)
    red = model.slab_reduced(f, w, a, t, k)
    r.line(f"   k {k:.5f}: row 1 of the reduced system {red[0, 0]:+.4f},"
           f" {red[0, 1]:+.4f}; C/A {am['C'] / am['A']:+.4f}")
    r.line(f"   s_nu there {am['s_nu']:.3f}; A {am['A']:.4f}, C {am['C']:.4f},"
           f" F {am['F']:.4f}, G {am['G']:.4f}")
    wn = water()
    g = 2 * w.D2 * math.sqrt(w.Sa2 / w.D2)
    r.line(f"   thermal albedo of water: g {g:.4f}, (1 - g)/(1 + g)"
           f" {(1 - g) / (1 + g):.3f}; D2 {wn.D2:.4f}")
    m6 = model.slab_critical_halfwidth(f, w, 10.0)
    r.line(f"   water 10 cm: critical half-thickness {m6:.2f} cm;")
    r.line(f"   coth(k1 T) {1 / math.tanh(math.sqrt(w.Sr1 / w.D1) * 10):.4f},"
           f" coth(k2 T) {1 / math.tanh(math.sqrt(w.Sa2 / w.D2) * 10):.4f}")
    r.line()


def part_j(r):
    _, refl = mats()
    k1, k2, sr = model.reflector_params(refl["water"])
    g = -(k1 / k2) * sr
    r.line("J. Water beside a face without net thermal current")
    r.line(f"   slab: G/F {g:+.2f}, thermal over fast flux at the face"
           f" {sr + g:.2f} (s_r alone {sr:.2f})")
    rt = trap_radius_one_position()
    sol, m = hrr_solve(rt)
    avg = m["phi2_fuel"] * sol.total_source()
    t = int(np.sum(sol.region == 0)) - 1
    fe = model.edge_value(sol, sol.phi1, t, water().D1, fuel("bu0").D1) / avg
    amp = fe / i0(k1 * rt)
    gg = -sr * amp * k1 * i1(k1 * rt) / (k2 * i1(k2 * rt))
    r.line(f"   trap r {rt:.3f} cm, same fast flux: first term {sr * amp:.1f},"
           f" centre {sr * amp + gg:.1f}")
    pe = model.edge_value(sol, sol.phi2, t, water().D2, fuel("bu0").D2) / avg
    r.line(f"   with the fuel of this core: second term"
           f" {(sr * fe - pe) / i0(k2 * rt):.2f}, centre {sol.phi2[0] / avg:.2f}")
    r.line()


def part_k(r):
    f, w = fuel("bu0"), water()
    half = data.reg("ch10.lattice_halfwidth_cm")
    ref = data.reg("ch10.gap_ref_distance_cm")
    r.line(f"K. Water gap 4 cm, fluxes over those of the fuel {ref:.0f} cm from"
           " the face")
    s = model.fd_solve([(w, 2.0), (f, half)], "slab", 0.05, bz2(),
                       "reflective", data.reg(TOL))
    i = int(np.sum(s.region == 0)) - 1
    ir = next(j for j in range(len(s.x)) if s.x[j] - 2.0 >= ref)
    p1 = model.edge_value(s, s.phi1, i, w.D1, f.D1) / s.phi1[ir]
    p2 = model.edge_value(s, s.phi2, i, w.D2, f.D2) / s.phi2[ir]
    si = s.phi2[ir] / s.phi1[ir]
    kap1, kap2, sr = model.reflector_params(model.with_transverse(w, bz2()))
    c1, c2 = math.cosh(kap1 * 2.0), math.cosh(kap2 * 2.0)
    r.line(f"   face: fast {p1:.4f}, thermal {p2:.4f}; phi2/phi1 in the fuel"
           f" {si:.4f}")
    t1, t2 = p2 / c2, sr * p1 / si * (1 / c1 - 1 / c2)
    r.line(f"   centre: {t1:.3f} + {t2:.3f} = {t1 + t2:.3f};"
           f" solver {s.phi2[0] / s.phi2[ir]:.3f}")
    q = s.source()
    r.line(f"   power of the first fuel cell {q[i + 1] / q[ir]:.3f}")
    r.line()


def part_l(r):
    rt = trap_radius_one_position()
    regions = model.hrr_regions(fuel(), water(), water(), rt, fuel_area(),
                                refl_width())
    ks = [model.fd_solve(regions, "cyl", 0.1, x * bz2(), "zero",
                         data.reg(TOL)).k for x in (1.0, 1.1)]
    r.line(f"L. B_z^2 ten per cent larger: k {ks[0]:.4f} -> {ks[1]:.4f},"
           f" {1e5 * model.reactivity(ks[1], ks[0]):+.0f} pcm")
    l1, l2, _ = model.lengths(fuel())
    for add in (0.0, 8.0):
        b2 = model.cylinder_buckling(22.72 + add, 60.0 + 2 * 8.0)
        r.line(f"   R + {add:.0f} cm: B^2 {b2:.5f}, cross term"
               f" {l1 * l2 * b2 ** 2:.4f}, error of k(M^2)"
               f" {100 * (model.k_modified_one_group(fuel(), b2) / model.k_bare(fuel(), b2) - 1):+.2f} %")


def part_m(r):
    f, refl = mats()
    a, t = test_halfwidth(), thickness()
    r.line()
    r.line("M. Net currents at the face, slab a = 15 cm (outward +), and the")
    r.line("   fate of 100 net fast neutrons that enter the reflector")
    rows = []
    for name in ("water", "graphite"):
        m, raw = refl[name], {"water": water, "graphite": graphite}[name]()
        am = model.slab_amplitudes(f, m, a, t, model.slab_k(f, m, a, t))
        k1, k2, sr = model.reflector_params(m)
        fl, gl = am["F"], am["G"]
        j1 = m.D1 * k1 * fl
        j2 = m.D2 * (sr * k1 * fl + k2 * gl)
        o1 = m.D1 * k1 * fl / math.cosh(k1 * t)
        o2 = m.D2 * (sr * k1 * fl / math.cosh(k1 * t)
                     + k2 * gl / math.cosh(k2 * t))
        y = np.linspace(0, t, 4861)
        p1 = fl * np.sinh(k1 * (t - y)) / math.cosh(k1 * t)
        p2 = gl * np.sinh(k2 * (t - y)) / math.cosh(k2 * t) + sr * p1
        i1_, i2_ = np.trapezoid(p1, y), np.trapezoid(p2, y)
        ax = bz2() * (raw.D1 * i1_ + raw.D2 * i2_)
        ab = raw.Sa1 * i1_ + raw.Sa2 * i2_
        rows.append([name, j1, j2, 100 * -j2 / j1, 100 * (o1 + o2) / j1,
                     100 * ax / j1, 100 * ab / j1, float((p2[:-1] / p1[:-1]).max())])
    r.table(["reflector", "J1", "J2", "back", "rear", "axial", "absorbed",
             "max p2/p1"], rows,
            ["s", ".4f", "+.4f", ".0f", ".0f", ".0f", ".0f", ".2f"])


# [start: burnupmap]
def fuel_at(burnup):
    """Two-group constants of burned fuel, linear between the four printed
    rows with burnup (the fresh row has no xenon, so it is left out)."""
    b = data.reg("hrr_xs2g.burnups_pct")[1:]
    rows = [fuel(n) for n in ("bu5", "bu10", "bu29", "bu48")]
    values = {f.name: float(np.interp(burnup, b, [getattr(x, f.name)
                                                  for x in rows]))
              for f in dataclasses.fields(rows[0]) if f.name != "name"}
    return model.replace(rows[0], name=f"LEU {burnup:g} %", **values)


def burnup_rings(groups):
    """Equivalent cylinder with the trap; fuel as rings (positions, burnup)
    from the trap outward. Returns k, centre/fuel, trap average/fuel, peak."""
    r = trap_radius_one_position()
    regions = [(water(), r)]
    for n, b in groups:
        r2 = math.sqrt(r * r + n * position_area() / math.pi)
        regions.append((fuel_at(b), r2 - r))
        r = r2
    regions.append((water(), refl_width()))
    s = model.fd_solve(regions, "cyl", 0.05, bz2(), "zero", data.reg(TOL))
    m = (s.region > 0) & (s.region <= len(groups))
    f, q = s.average(s.phi2, m), s.source()
    return (s.k, s.phi2[0] / f, s.average(s.phi2, s.region == 0) / f,
            q[m].max() / s.average(q, m))
# [end: burnupmap]


def part_n(r):
    cells = data.reg("hrr.bol_burnup_map_pct")
    mean = sum(cells) / len(cells)
    levels = sorted(set(cells), reverse=True)
    rings = [(cells.count(b), b) for b in levels]
    r.line()
    r.line("N. Benchmark burnup map as rings, most burned beside the trap:")
    r.line("   " + ", ".join(f"{n} positions {b} %" for n, b in rings))
    cases = [(f"uniform {mean:.1f} %", [(len(cells), mean)]),
             ("map, 45/25/5", rings),
             ("map, 45/5/25", [rings[0], rings[2], rings[1]])]
    rows = [[n] + list(burnup_rings(g)) for n, g in cases]
    r.table(["fuel", "k", "centre/fuel", "trap/fuel", "peak"], rows,
            ["s", ".4f", ".2f", ".2f", ".2f"])
    for name, _, f, t, c, _ in labs():
        r.line(f"   map over {name:4s}: centre {100 * (rows[1][2] / (c / f) - 1):+.1f} %,"
               f" trap average {100 * (rows[1][3] / (t / f) - 1):+.1f} %")
    # fig-ch10-anl: rows 1-4 models of the chapter, rows 5-7 published
    state = lessons_v.state()
    bars = [one_group_trap.solve()[0]["centre"], state[0]["bu0"][2],
            state[2][1], rows[1][2]] + [c / f for _, _, f, _, c, _ in labs()]
    write_csv("diagrams/data/ch10-anl.csv", ["i", "model", "published"],
              [[i + 1, v if i < 4 else "nan", v if i > 3 else "nan"]
               for i, v in enumerate(bars)])


def main():
    r = Report()
    for fn in (part_a, part_b, part_c, part_d, part_e, part_f, part_g, part_h,
               part_i, part_j, part_k, part_l, part_m, part_n):
        fn(r)
    r.save("companion/ch10/expected/lesson_w.txt")


if __name__ == "__main__":
    main()
