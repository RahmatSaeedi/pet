"""Chapter 10 (v4) lesson outputs: the hand calculations of the lessons,
checked by the program (one file per lesson group).

  lesson_b.txt  transverse leakage D B_z^2 of the 1-D models
  lesson_c.txt  characteristic equation, bare cylinder k by hand, cross term
  lesson_d.txt  reduced 2x2 determinant of the reflected slab, amplitudes
  lesson_e.txt  one-group reflector savings: exact and small-B forms
  lesson_f.txt  analytic two-group reflected cylinder against finite volume
  lesson_g.txt  thermal peak in the reflector; one water gap profile
  lesson_h.txt  trap interior from its surface fluxes; load fit; anchor

Every input is a register value (tag b) or a ledger assumption (tag c).
"""
from __future__ import annotations

import math
import os

import numpy as np
from scipy.special import i0, i1, j0, j1, k0, k1

from slabcase import mats, thickness, test_halfwidth
from common import (bz2, data, fuel, fuel_area, height_ext, hrr_solve, model,
                    refl_width, trap_radius_one_position, water, graphite)
from homayoun.report import Report, ROOT, write_csv


# --------------------------------------------------------------- lesson b
# [start: transverse]
def transverse():
    b = bz2()
    rows = []
    for m in (fuel("bu0"), water()):
        rows.append((m.name, m.D1 * b, m.D2 * b, m.Sr1, m.Sa2,
                     m.D1 * b / m.Sr1, m.D2 * b / m.Sa2))
    return height_ext(), b, rows
# [end: transverse]


def lesson_b():
    h, b, rows = transverse()
    r = Report()
    r.line("Transverse leakage of the 1-D models (height of the HRR)")
    r.kv("extrapolated height H_ext", h, ".1f", "cm")
    r.kv("B_z^2 = (pi/H_ext)^2", b, ".4e", "cm^-2")
    r.line()
    r.table(["material", "D1 Bz^2", "D2 Bz^2", "S_R1", "Sa2", "ratio 1",
             "ratio 2"],
            [list(x) for x in rows],
            ["s", ".3e", ".3e", ".4e", ".4e", ".4f", ".4f"])
    r.line("ratio g: D_g B_z^2 divided by the removal (g = 1) or the")
    r.line("absorption (g = 2) of the same group")
    r.save("companion/ch10/expected/lesson_b.txt")


# --------------------------------------------------------------- lesson c
# [start: characteristic]
def characteristic(m, k=1.0):
    """Coefficients of D1 D2 X^2 + b X + c = 0 with X = B^2 (eq-ch10-quadratic)."""
    a = m.D1 * m.D2
    b = m.D1 * m.Sa2 + m.D2 * (m.Sr1 - m.nSf1 / k)
    c = (m.Sr1 - m.nSf1 / k) * m.Sa2 - m.nSf2 / k * m.S12
    disc = b * b - 4 * a * c
    return a, b, c, disc
# [end: characteristic]


def lesson_c():
    f = fuel("bu0")
    a, b, c, disc = characteristic(f)
    mu2, nu2 = model.bucklings(f, 1.0)
    rad, hx = data.reg("hrr.fuel_trap_radius_cm"), height_ext()
    br2, bz = (model.J0_ZERO / rad) ** 2, (math.pi / hx) ** 2
    b2 = br2 + bz
    fast_den = f.Sr1 + f.D1 * b2
    th_den = f.Sa2 + f.D2 * b2
    term1 = f.nSf1 / fast_den
    term2 = f.S12 / fast_den * f.nSf2 / th_den
    l1, l2, m2 = model.lengths(f)
    prod = (1 + l1 * b2) * (1 + l2 * b2)
    anl = data.reg("hrr.anl_buckling_cm2")
    r = Report()
    r.line("Fresh LEU (EIR 0 %), characteristic equation at k = 1")
    r.kv("cA = D1 D2 (with B^4)", a, ".5f", "cm^2")
    r.kv("cB = D1 Sa2 + D2 (S_R1 - nuSf1)", b, ".6f", "")
    r.kv("cC = (S_R1 - nuSf1) Sa2 - nuSf2 S12", c, ".4e", "cm^-2")
    r.kv("discriminant cB^2 - 4 cA cC", disc, ".4e", "")
    r.kv("root mu^2", mu2, ".6f", "cm^-2")
    r.kv("root -nu^2", -nu2, ".5f", "cm^-2")
    r.kv("product of the roots cC/cA", c / a, ".4e", "cm^-4")
    r.save("companion/ch10/expected/lesson_c_char.txt")
    r = Report()
    r.line(f"Bare cylinder R = {rad:.2f} cm, H_ext = {hx:.0f} cm, by hand")
    r.kv("(j0/R)^2", br2, ".6f", "cm^-2")
    r.kv("(pi/H_ext)^2", bz, ".6f", "cm^-2")
    r.kv("B^2", b2, ".6f", "cm^-2")
    r.kv("S_R1 + D1 B^2", fast_den, ".6f", "cm^-1")
    r.kv("Sa2 + D2 B^2", th_den, ".6f", "cm^-1")
    r.kv("fast-fission term", term1, ".5f")
    r.kv("thermal term", term2, ".5f")
    r.kv("k = sum", term1 + term2, ".5f")
    r.kv("coupling phi2/phi1 = S12/(Sa2 + D2 B^2)", f.S12 / th_den, ".5f")
    r.save("companion/ch10/expected/lesson_c_bare.txt")
    r = Report()
    r.line(f"Cross term at the bare-cylinder B^2 = {b2:.6f} cm^-2")
    r.kv("1 + M^2 B^2", 1 + m2 * b2, ".5f")
    r.kv("(1 + L1^2 B^2)(1 + L2^2 B^2)", prod, ".5f")
    r.kv("L1^2 L2^2 B^4", l1 * l2 * b2 * b2, ".5f")
    r.line()
    r.line(f"With the ANL buckling B^2 = {anl:.4e} cm^-2 (Chapter 9)")
    r.kv("two-group k (exact)", model.k_bare(f, anl), ".5f")
    r.kv("k_inf / product (textbook)", model.k_one_group_product(f, anl), ".5f")
    r.kv("k_inf / (1 + M^2 B^2)", model.k_modified_one_group(f, anl), ".5f")
    r.save("companion/ch10/expected/lesson_c_cross.txt")


# --------------------------------------------------------------- lesson d
# [start: reduced]
def reduced_scan(halfwidths):
    f, refl = mats()
    w, t = refl["water"], thickness()
    rows = []
    for a in halfwidths:
        m = model.slab_reduced(f, w, a, t, 1.0)
        rows.append((a, m[0, 0], m[0, 1], m[1, 0], m[1, 1],
                     model.slab_reduced_det(f, w, a, t, 1.0)))
    return rows
# [end: reduced]


def lesson_d():
    f, refl = mats()
    w, t = refl["water"], thickness()
    rows = reduced_scan([5.5, 6.0, 6.5])
    (a1, *_, d1), (a2, *_, d2) = rows[1], rows[2]
    a_sec = a2 - d2 * (a2 - a1) / (d2 - d1)
    a_c = model.slab_critical_halfwidth(f, w, t)
    a = test_halfwidth()
    k_a = model.slab_k(f, w, a, t)
    amp = model.slab_amplitudes(f, w, a, t, k_a)
    amp_c = model.slab_amplitudes(f, w, a_c, t, 1.0)
    r = Report()
    r.line("Reduced 2x2 matrix of the water-reflected slab at k = 1")
    r.line("(fresh LEU, transverse leakage, water 24.3 cm); entries D x kappa,")
    r.line("dimensionless")
    r.table(["a cm", "m11", "m12", "m21", "m22", "det"],
            [[x[0], x[1], x[2], x[3], x[4], f"{x[5]:+.4e}"] for x in rows],
            [".2f", ".5f", ".5f", ".5f", ".5f", "s"])
    r.kv("secant between 6.0 and 6.5 cm", a_sec, ".3f", "cm")
    r.kv("root (bisection to 1e-12)", a_c, ".4f", "cm")
    r.line()
    r.line("Amplitudes, phi1(0) = 1 (A, C core; F, G reflector)")
    r.table(["case", "k", "A", "C", "F", "G"],
            [["critical a = %.3f" % a_c, 1.0, amp_c["A"], amp_c["C"],
              amp_c["F"], amp_c["G"]],
             ["a = %.1f cm" % a, k_a, amp["A"], amp["C"], amp["F"],
              amp["G"]]],
            ["s", ".5f", ".5f", "+.5f", ".5f", "+.5f"])
    r.kv("a = 15: mu", amp["mu"], ".5f", "cm^-1")
    r.kv("a = 15: nu", amp["nu"], ".5f", "cm^-1")
    r.kv("a = 15: s_mu", amp["s_mu"], ".5f")
    r.kv("a = 15: s_nu", amp["s_nu"], ".5f")
    r.kv("a = 15: phi1 at the interface", amp["phi1_a"], ".4f")
    r.kv("a = 15: phi2 at the interface", amp["phi2_a"], ".4f")
    r.kv("a = 15: transient part of phi2(a)", amp["s_nu"] * amp["C"], "+.4f")
    r.kv("a = 15: phi2(0)", amp["s_mu"] * amp["A"]
         + amp["s_nu"] * amp["C"] / math.cosh(amp["nu"] * a), ".4f")
    r.save("companion/ch10/expected/lesson_d.txt")


# --------------------------------------------------------------- lesson e
# [start: savings1]
def savings_one_group(t):
    """One-group savings of the slab problem, water reflector, thermal
    constants (eq-ch10-delta1 and its small-B form)."""
    f, refl = mats()
    w = refl["water"]
    kinf, m2 = model.kinf(f), model.lengths(f)[2]
    b = math.sqrt((kinf - 1) / m2)
    lr = 1 / model.reflector_params(w)[1]
    exact = model.one_group_savings(f.D2, w.D2, lr, b, t)
    small = model.one_group_savings_small(f.D2, w.D2, lr, t)
    return dict(kinf=kinf, m2=m2, b=b, lr=lr, ratio=f.D2 / w.D2,
                x=f.D2 / w.D2 * b * lr, exact=exact, small=small)
# [end: savings1]


def lesson_e():
    r = Report()
    r.line("One-group reflector savings, slab problem, water (thermal")
    r.line("constants of both regions; modified one-group buckling)")
    s = savings_one_group(math.inf)
    r.kv("k_inf,z (wide slab, axial leakage)", s["kinf"], ".5f")
    r.kv("M_z^2 (with axial leakage)", s["m2"], ".3f", "cm^2")
    r.kv("B = sqrt((k_inf,z - 1)/M_z^2)", s["b"], ".5f", "cm^-1")
    r.kv("Dc/Dr = D2(fuel)/D2(water)", s["ratio"], ".4f")
    r.kv("L_r = 1/kappa2", s["lr"], ".4f", "cm")
    r.kv("x = (Dc/Dr) B L_r", s["x"], ".4f")
    r.line()
    r.table(["T cm", "tanh(T/L_r)", "delta exact", "delta small-B"],
            [[t, 1.0 if math.isinf(t) else math.tanh(t / s["lr"]),
              savings_one_group(t)["exact"], savings_one_group(t)["small"]]
             for t in (2.0, 5.0, 10.0, math.inf)],
            [".1f", ".4f", ".3f", ".3f"])
    r.save("companion/ch10/expected/lesson_e.txt")


# --------------------------------------------------------------- lesson f
# [start: cylinder]
def cylinder():
    f, refl = mats()
    w, t = refl["water"], thickness()
    rad = data.reg("hrr.fuel_trap_radius_cm")
    k_an = model.cyl_k(f, w, rad, t)
    fv = [(h, model.fd_solve([(f, rad), (w, t)], "cyl", h, 0.0, "zero",
                             1e-11).k) for h in (0.2, 0.1, 0.05)]
    mu2, nu2 = model.bucklings(f, k_an)
    k1, k2, sr = model.reflector_params(w)
    return dict(rad=rad, t=t, k=k_an, fv=fv, mu=math.sqrt(mu2),
                nu=math.sqrt(nu2), k1=k1, k2=k2, sr=sr)
# [end: cylinder]


def lesson_f():
    c = cylinder()
    rad = c["rad"]
    r = Report()
    r.line(f"Two-group reflected cylinder: fresh LEU R = {rad:.2f} cm, water")
    r.line(f"{c['t']:.1f} cm, phi = 0 outside, transverse leakage H_ext 76 cm")
    r.kv("k from the 4x4 determinant", c["k"], ".6f")
    for h, k in c["fv"]:
        r.kv(f"k finite volume, h = {h:.2f} cm", k, ".6f")
    r.line()
    r.line("Bessel values at the interface (at the critical k)")
    rows = [["mu R", c["mu"] * rad, j0(c["mu"] * rad), j1(c["mu"] * rad)],
            ["nu R", c["nu"] * rad, i0(c["nu"] * rad), i1(c["nu"] * rad)],
            ["kappa1 R", c["k1"] * rad, k0(c["k1"] * rad), k1(c["k1"] * rad)],
            ["kappa2 R", c["k2"] * rad, k0(c["k2"] * rad), k1(c["k2"] * rad)]]
    r.table(["argument", "value", "f0", "f1"], rows,
            ["s", ".4f", ".5e", ".5e"])
    r.line("f0, f1: J0, J1 for mu R; I0, I1 for nu R; K0, K1 for kappa R")
    r.kv("I1/I0 at nu R", i1(c["nu"] * rad) / i0(c["nu"] * rad), ".5f")
    r.kv("K1/K0 at kappa1 R", k1(c["k1"] * rad) / k0(c["k1"] * rad), ".5f")
    r.kv("K1/K0 at kappa2 R", k1(c["k2"] * rad) / k0(c["k2"] * rad), ".5f")
    r.save("companion/ch10/expected/lesson_f.txt")


# --------------------------------------------------------------- lesson g
# [start: peak]
def peak():
    f, refl = mats()
    t, a = thickness(), test_halfwidth()
    out = []
    for name in ("water", "graphite"):
        rr = refl[name]
        k_a = model.slab_k(f, rr, a, t)
        amp = model.slab_amplitudes(f, rr, a, t, k_a)
        y_formula = model.reflector_peak_semi_inf(rr, amp["F"], amp["G"])
        x = np.linspace(a, a + t, 24301)
        p1, p2 = model.slab_fluxes(f, rr, a, t, x, k_a)
        i = int(np.argmax(p2))
        k1, k2, sr = model.reflector_params(rr)
        slope = -(k2 * amp["G"] + k1 * sr * amp["F"])   # dphi2/dy at y = 0
        out.append(dict(name=name, k=k_a, F=amp["F"], G=amp["G"], k1=k1,
                        k2=k2, sr=sr, y_formula=y_formula, y_num=x[i] - a,
                        ratio=p2[i] / amp["phi2_a"], slope=slope,
                        arg=-k2 * amp["G"] / (k1 * sr * amp["F"])))
    return out
# [end: peak]


def gap_profile(width=4.0):
    f, w = fuel("bu0"), water()
    half = data.reg("ch10.lattice_halfwidth_cm")
    sol = model.fd_solve([(w, width / 2), (f, half)], "slab", 0.05, bz2(),
                         "reflective", data.reg("ch10.tol_k"))
    pts = [0.0, width / 2 - 0.025, width / 2 + 0.025, width / 2 + 1.0,
           width / 2 + 3.0, width / 2 + 6.0, width / 2 + 20.0, half - 0.025]
    # one reference for text, figure and WE 10-9: the first fuel cell whose
    # centre is at least 20 cm from the gap face
    j = int(np.argmax(sol.x - width / 2
                      >= data.reg("ch10.gap_ref_distance_cm")))
    ref, ref1 = sol.phi2[j], sol.phi1[j]
    rows = [(p, np.interp(p, sol.x, sol.phi1) / ref1,
             np.interp(p, sol.x, sol.phi2) / ref) for p in pts]
    return sol.k, rows


def lesson_g():
    r = Report()
    r.line("Thermal maximum in the reflector, slab a = 15 cm, T = 24.3 cm")
    r.line("(y = distance from the interface; phi1(0) = 1)")
    rows = []
    for s in peak():
        rows.append([s["name"], s["k1"], s["k2"], s["sr"], s["F"], s["G"],
                     s["arg"], s["y_formula"], s["y_num"]])
    r.table(["refl.", "kappa1", "kappa2", "s_r", "F", "G", "arg",
             "y* formula", "y* exact"],
            rows, ["s", ".4f", ".4f", "+.3f", ".4f", "+.4f", ".3f", ".2f",
                   ".2f"])
    r.line("arg = -kappa2 G/(kappa1 s_r F); y* = ln(arg)/(kappa2 - kappa1)")
    for s in peak():
        r.kv(f"{s['name']}: dphi2/dy at y = 0", s["slope"], "+.4f", "cm^-1")
        r.kv(f"{s['name']}: phi2(peak)/phi2(interface)", s["ratio"], ".4f")
    r.save("companion/ch10/expected/lesson_g_peak.txt")
    r = Report()
    k, prof = gap_profile()
    r.line(f"One water gap 4 cm wide, fresh LEU lattice (k = {k:.5f});")
    r.line("fluxes of each group over those of the fuel 20 cm from the face")
    r.table(["x cm", "phi1", "phi2"], [list(p) for p in prof],
            [".3f", ".4f", ".4f"])
    r.line("x = 0: gap centre; 1.975 and 2.025: last water, first fuel cell")
    r.save("companion/ch10/expected/lesson_g_gap.txt")


# --------------------------------------------------------------- lesson h
def ch06_trap_factor() -> tuple[float, float]:
    """phi_th / phi_2 of the benchmark trap from Chapter 6's benchmark lesson
    (1/E tail removed, Maxwellian with v0; sec-ch06-f-composite)."""
    path = os.path.join(ROOT, "companion", "ch06", "expected",
                        "lesson_benchmark.txt")
    vals = {}
    for line in open(path, encoding="utf-8"):
        if line.startswith("trap average, thermal group"):
            vals["phi2"] = float(line.split()[-1])
        if line.startswith("trap: phi_th with f = "):
            vals["phith"] = float(line.split()[-1])
    return vals["phith"] / vals["phi2"], vals["phith"]


# [start: interior]
def interior():
    rt = trap_radius_one_position()
    sol, met = hrr_solve(rt)
    w = model.with_transverse(water(), bz2())
    f = model.with_transverse(fuel("bu0"), bz2())
    i = int(np.max(np.where(sol.region == 0)[0]))
    p1e = model.edge_value(sol, sol.phi1, i, w.D1, f.D1)
    p2e = model.edge_value(sol, sol.phi2, i, w.D2, f.D2)
    c1, c2 = model.trap_interior(w, rt, p1e, p2e, 0.0)
    k1, k2, sr = model.reflector_params(w)
    return dict(rt=rt, p1e=p1e, p2e=p2e, c1=c1, c2=c2, fv1=sol.phi1[0],
                fv2=sol.phi2[0], k1=k1, k2=k2, sr=sr, i01=i0(k1 * rt),
                i02=i0(k2 * rt), fuel2=met["phi2_fuel"] * sol.total_source())
# [end: interior]


def lesson_h():
    s = interior()
    r = Report()
    r.line(f"Trap interior from its surface fluxes, r_t = {s['rt']:.3f} cm")
    r.line("(water with transverse leakage; FV fluxes, phi1 max = 1)")
    r.kv("kappa1, kappa2", f"{s['k1']:.5f}, {s['k2']:.5f}", "", "cm^-1")
    r.kv("s_r", s["sr"], ".4f")
    r.kv("I0(kappa1 r_t), I0(kappa2 r_t)", f"{s['i01']:.4f}, {s['i02']:.4f}")
    r.kv("phi1 on the trap surface", s["p1e"], ".4f")
    r.kv("phi2 on the trap surface", s["p2e"], ".4f")
    r.kv("F = phi1e / I0(kappa1 r_t)", s["p1e"] / s["i01"], ".4f")
    r.kv("G = (phi2e - s_r phi1e) / I0(kappa2 r_t)",
         (s["p2e"] - s["sr"] * s["p1e"]) / s["i02"], "+.4f")
    r.kv("phi1(0): formula / finite volume",
         f"{s['c1']:.4f} / {s['fv1']:.4f}")
    r.kv("phi2(0): formula / finite volume",
         f"{s['c2']:.4f} / {s['fv2']:.4f}")
    r.kv("phi2(0) / phi2(surface)", s["fv2"] / s["p2e"], ".4f")
    r.kv("phi2(0) / fuel average phi2", s["fv2"] / s["fuel2"], ".4f")
    r.save("companion/ch10/expected/lesson_h_interior.txt")
    r = Report()
    # load fit (WE 10-10 data, read from its output)
    dsa, ratio = [], []
    path = os.path.join(ROOT, "companion", "ch10", "expected",
                        "we10_target_load.txt")
    for line in open(path, encoding="utf-8"):
        p = line.split()
        if p and p[0].replace(".", "", 1).isdigit() and float(p[0]) > 0:
            dsa.append(float(p[0]))
            ratio.append(float(p[3]))
    se = model.depression_fit(dsa, ratio)
    w = model.with_transverse(water(), bz2())
    r.line("Flux depression by a homogenized target, phi/phi0 = "
           "1/(1 + dSa2/S_eff)")
    r.kv("S_eff (least squares through 0)", se, ".4f", "cm^-1")
    r.kv("water Sa2 + D2 B_z^2 in the trap", w.Sa2, ".4f", "cm^-1")
    r.kv("S_eff minus that (escape part)", se - w.Sa2, ".4f", "cm^-1")
    r.table(["dSa2 1/cm", "phi/phi0 FV", "1/(1+dSa2/S_eff)"],
            [[d, q, 1 / (1 + d / se)] for d, q in zip(dsa, ratio)],
            [".3f", ".4f", ".4f"])
    grid = np.linspace(0.0, 0.06, 61)
    write_csv("diagrams/data/ch10-load.csv", ["dsa", "fit"],
              [[g, 1 / (1 + g / se)] for g in grid])
    write_csv("diagrams/data/ch10-load-points.csv", ["dsa", "ratio"],
              [[0.0, 1.0]] + [[d, q] for d, q in zip(dsa, ratio)])
    r.save("companion/ch10/expected/lesson_h_load.txt")
    r = Report()
    fac, phith_anl = ch06_trap_factor()
    r.line("Thermal-group flux phi_2 (n vbar kind) and phi_th = n_th v0")
    r.kv("Chapter 6: trap phi_th / phi_2", fac, ".4f")
    r.kv("Chapter 6: ANL trap average phi_th", phith_anl, ".4e", "n/cm2/s")
    a = anchor()
    r.line()
    r.line("Anchor: model fuel-average phi_2 = ANL core-average thermal group")
    r.kv("ANL BOL fuel-region average phi_2", a["core"], ".4e", "n/cm2/s")
    r.kv("model (fresh) trap average / fuel average", a["trap_ratio"], ".4f")
    r.kv("model (fresh) trap centre / fuel average", a["centre_ratio"], ".4f")
    r.kv("model (fresh) trap average phi_2", a["trap"], ".4e", "n/cm2/s")
    r.kv("ANL BOL trap average phi_2", a["trap_anl"], ".4e", "n/cm2/s")
    r.kv("model / ANL, trap average", a["trap"] / a["trap_anl"], ".4f")
    r.kv("model (fresh) trap average phi_th (x factor)", a["trap"] * fac,
         ".4e",
         "n/cm2/s")
    r.kv("axial average / midplane (H 60, H_ext 76)", a["axial"], ".4f")
    r.kv("model (fresh) trap centre phi_2, midplane", a["centre"] / a["axial"],
         ".4e", "n/cm2/s")
    r.save("companion/ch10/expected/lesson_h_anchor.txt")


# [start: anchor]
def anchor():
    rt = trap_radius_one_position()
    _, m = hrr_solve(rt)
    bol = data.reg("hrr_anl.flux_leu_bol")
    core = bol[3]
    axial = model.chopped_cosine_avg(data.reg("hrr.active_height") / 10.0,
                                     height_ext())
    tr = m["phi2_trap"] / m["phi2_fuel"]
    cr = m["phi2_centre"] / m["phi2_fuel"]
    return dict(core=core, trap_ratio=tr, centre_ratio=cr, trap=tr * core,
                centre=cr * core, trap_anl=bol[4], axial=axial)
# [end: anchor]


# [start: size]
def size_scan(radii=(1.0, 2.0, 3.0, 4.456, 6.0, 8.0, 10.0)):
    """Trap surface and centre fluxes at fixed power (relative to the
    fuel-average phi_2 with the benchmark trap) and the trap balance."""
    w = model.with_transverse(water(), bz2())
    f = model.with_transverse(fuel("bu0"), bz2())
    _, ref = hrr_solve(trap_radius_one_position())
    unit = ref["phi2_fuel"]
    rows = []
    for rt in radii:
        sol, met = hrr_solve(rt)
        p = sol.total_source()
        i = int(np.max(np.where(sol.region == 0)[0]))
        p1e = model.edge_value(sol, sol.phi1, i, w.D1, f.D1) / p
        p2e = model.edge_value(sol, sol.phi2, i, w.D2, f.D2) / p
        t = sol.region == 0
        v = sol.vol[t]
        born = w.S12 * float(np.sum(sol.phi1[t] * v)) / p
        absorbed = w.Sa2 * float(np.sum(sol.phi2[t] * v)) / p
        rows.append([rt, p1e / unit, p2e / unit, met["phi2_centre"] / unit,
                     met["phi2_centre"] / p2e, born, absorbed / born])
    ref_born = next(r_[5] for r_ in rows if abs(r_[0] - 4.456) < 1e-3)
    for r_ in rows:
        r_[5] /= ref_born
    return rows
# [end: size]


def lesson_h_size():
    rows = size_scan()
    r = Report()
    r.line("Trap radius: surface and centre fluxes at fixed power (relative")
    r.line("to the fuel-average phi_2 with the benchmark trap) and balance")
    r.table(["r_t cm", "phi1 surf", "phi2 surf", "phi2 centre", "centre/surf",
             "source", "absorbed"],
            [list(x) for x in rows],
            [".3f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line("source: thermal neutrons born in the trap per unit power")
    r.line("(benchmark trap = 1); absorbed: thermal absorptions in the trap")
    r.line("water per thermal neutron born in it")
    r.save("companion/ch10/expected/lesson_h_size.txt")


def main():
    lesson_b()
    lesson_c()
    lesson_d()
    lesson_e()
    lesson_f()
    lesson_g()
    lesson_h()
    lesson_h_size()


if __name__ == "__main__":
    main()
