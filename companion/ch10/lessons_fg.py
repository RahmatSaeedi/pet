"""Chapter 10 (v4) lesson outputs for groups f and g (hand-calculation
checks that lessons.py does not print).

  lesson_fg_cyl.txt    entries of the 4x4 reflected-cylinder matrix at the
                       critical k, reflector logarithmic slopes
  lesson_fg_hrr.txt    equal-area radii, reactivity steps in pcm and $
  lesson_fg_gap.txt    gap centre from the fluxes on the gap face
  lesson_fg_power.txt  power density at the fuel edge next to the trap

Every input is a register value (tag b) or a ledger assumption (tag c).
"""
from __future__ import annotations

import math

import numpy as np

from slabcase import mats, thickness
from common import (bz2, data, fuel, hrr_solve, model, position_area,
                    refl_width, trap_radius_one_position, water)
from homayoun.report import Report


def lesson_cyl():
    f, refl = mats()
    w, t = refl["water"], thickness()
    rad = data.reg("hrr.fuel_trap_radius_cm")
    k = model.cyl_k(f, w, rad, t)
    mtx = model.cyl_matrix(f, w, rad, t, k)
    k1, k2, sr = model.reflector_params(w)
    _, l1 = model._zn(k1, rad, rad + t)
    _, l2 = model._zn(k2, rad, rad + t)
    _, l1i = model._zn(k1, rad, math.inf)
    _, l2i = model._zn(k2, rad, math.inf)
    mu2, nu2 = model.bucklings(f, k)
    r = Report()
    r.line(f"Reflected cylinder at its critical k = {k:.6f}")
    r.kv("mu, nu", f"{math.sqrt(mu2):.5f}, {math.sqrt(nu2):.5f}", "",
         "cm^-1")
    r.kv("s_mu, s_nu", f"{model.coupling(f, mu2):.5f}, "
         f"{model.coupling(f, -nu2):.5f}")
    r.kv("s_r (water)", sr, ".4f")
    r.line()
    r.line("Logarithmic slope Z'/Z of the reflector functions at r = R")
    r.table(["group", "kappa", "T = 24.3 cm", "T = inf", "slab -kappa"],
            [["fast", k1, l1, l1i, -k1], ["thermal", k2, l2, l2i, -k2]],
            ["s", ".5f", ".5f", ".5f", ".5f"])
    r.line()
    r.line("Matrix rows (unknowns A, C, F, G)")
    for i, row in enumerate(mtx, start=1):
        r.line(f"row {i}: " + "  ".join(f"{v:+.5e}" for v in row))
    r.kv("determinant at the critical k", float(np.linalg.det(mtx)), "+.2e")
    r.save("companion/ch10/expected/lesson_fg_cyl.txt")


def lesson_hrr():
    a = position_area()
    rt = trap_radius_one_position()
    n = data.reg("hrr.n_standard") + data.reg("hrr.n_control")
    r26 = math.sqrt((n + 1) * a / math.pi)
    beta = data.reg("hrr.beta_eff")
    _, m_t = hrr_solve(rt)
    _, m_0 = hrr_solve(0.0)
    k_trap, k_none = m_t["k"], m_0["k"]
    r = Report()
    r.line("Equivalent cylinder: areas and reactivity steps")
    r.kv("area of one position (7.7 x 8.1)", a, ".2f", "cm^2")
    r.kv("fuel positions (standard + control)", n, "d")
    r.kv("radius of 26 positions", r26, ".3f", "cm")
    r.kv("trap radius (one position)", rt, ".3f", "cm")
    r.kv("beta_eff (ANL, LEU)", beta, ".6f")
    r.line()
    r.kv("k, 25 fuel without a trap (R smaller)", k_none, ".5f")
    r.kv("k, 25 fuel + trap", k_trap, ".5f")
    d = model.reactivity(k_trap, k_none)
    r.kv("trap vs no trap, same fuel: pcm", 1e5 * d, "+.0f")
    r.kv("trap vs no trap, same fuel: $", d / beta, "+.3f")
    k26 = model.fd_solve([(fuel("bu0"), r26), (water(), refl_width())],
                         "cyl", 0.1, bz2(), "zero",
                         data.reg("ch10.tol_k")).k
    d2 = model.reactivity(k_trap, k26)
    r.kv("trap vs fuel in the position: pcm", 1e5 * d2, "+.0f")
    r.kv("trap vs fuel in the position: $", d2 / beta, "+.3f")
    from scipy.optimize import brentq
    f0 = fuel("bu0")
    hx = math.pi / math.sqrt(bz2())
    def gap_k(x):
        return model.k_bare(f0, model.cylinder_buckling(r26 + x, hx)) - k26
    dl = brentq(gap_k, 0.0, 30.0)
    r.line()
    r.kv("k, 26 fuel + water 24.3 cm", k26, ".5f")
    r.kv("bare radius giving that k", r26 + dl, ".2f", "cm")
    r.kv("equivalent radial savings", dl, ".2f", "cm")
    r.save("companion/ch10/expected/lesson_fg_hrr.txt")


# [start: gapcentre]
def gap_centre(width=4.0):
    """Fluxes at the centre of a water gap from those on its face:
    phi1 = F cosh(k1 x), phi2 = G cosh(k2 x) + s_r F cosh(k1 x)."""
    f, w = fuel("bu0"), water()
    wt = model.with_transverse(w, bz2())
    ft = model.with_transverse(f, bz2())
    half = data.reg("ch10.lattice_halfwidth_cm")
    sol = model.fd_solve([(w, width / 2), (f, half)], "slab", 0.05, bz2(),
                         "reflective", data.reg("ch10.tol_k"))
    i = int(np.max(np.where(sol.region == 0)[0]))
    p1e = model.edge_value(sol, sol.phi1, i, wt.D1, ft.D1)
    p2e = model.edge_value(sol, sol.phi2, i, wt.D2, ft.D2)
    k1, k2, sr = model.reflector_params(wt)
    h = width / 2
    F = p1e / math.cosh(k1 * h)
    G = (p2e - sr * p1e) / math.cosh(k2 * h)
    # reference: fuel 20 cm from the gap face, as in WE 10-9
    j = int(np.argmax(sol.x - h >= data.reg("ch10.gap_ref_distance_cm")))
    far1, far2 = sol.phi1[j], sol.phi2[j]
    return dict(h=h, k1=k1, k2=k2, sr=sr, p1e=p1e / far1, p2e=p2e / far2,
                F=F / far1, G=G / far2, c1=F / far1,
                c2=(G + sr * F) / far2, fv1=sol.phi1[0] / far1,
                fv2=sol.phi2[0] / far2, ch1=math.cosh(k1 * h),
                ch2=math.cosh(k2 * h), ratio=far2 / far1)
# [end: gapcentre]


def lesson_gap():
    s = gap_centre()
    r = Report()
    r.line(f"Water gap 4 cm: centre from the face fluxes (half-width "
           f"{s['h']:.1f} cm)")
    r.line("fluxes of each group over those of the fuel 20 cm from the face")
    r.kv("kappa1, kappa2 (water + D B_z^2)",
         f"{s['k1']:.5f}, {s['k2']:.5f}", "", "cm^-1")
    r.kv("s_r", s["sr"], ".4f")
    r.kv("cosh(kappa1 h), cosh(kappa2 h)", f"{s['ch1']:.4f}, {s['ch2']:.4f}")
    r.kv("phi2/phi1 of that fuel", s["ratio"], ".4f")
    r.kv("phi1 on the gap face", s["p1e"], ".4f")
    r.kv("the same over phi2 of that fuel", s["p1e"] / s["ratio"],
         ".4f")
    r.kv("phi2 on the gap face", s["p2e"], ".4f")
    r.save("companion/ch10/expected/lesson_fg_gap_in.txt")
    r = Report()
    r.line("Water gap 4 cm: centre, hand formula against finite volume")
    r.kv("phi1(0): formula / finite volume",
         f"{s['c1']:.4f} / {s['fv1']:.4f}")
    r.kv("phi2(0): formula / finite volume",
         f"{s['c2']:.4f} / {s['fv2']:.4f}")
    r.save("companion/ch10/expected/lesson_fg_gap.txt")


def lesson_power():
    f = fuel("bu0")
    rt = trap_radius_one_position()
    sol, m = hrr_solve(rt)
    fuel_mask = sol.region == 1
    i = int(np.min(np.where(fuel_mask)[0]))
    j = int(np.max(np.where(fuel_mask)[0]))
    a1 = sol.average(sol.phi1, fuel_mask)
    a2 = sol.average(sol.phi2, fuel_mask)
    q = sol.source()
    r = Report()
    r.line("Fluxes in the fuel, equivalent cylinder with the trap (solver)")
    r.line("(relative to the fuel-average phi_2)")
    rows = []
    for name, idx in (("inner edge", i), ("outer edge", j)):
        p1, p2 = sol.phi1[idx] / a2, sol.phi2[idx] / a2
        rows.append([name, sol.x[idx], p1, p2, f.nSf1 * p1, f.nSf2 * p2])
    rows.append(["fuel average", "-", a1 / a2, 1.0,
                 f.nSf1 * a1 / a2, f.nSf2])
    r.table(["cell", "r cm", "phi1", "phi2"], [x[:4] for x in rows],
            ["s", ".2f", ".3f", ".3f"])
    r.save("companion/ch10/expected/lesson_fg_power_in.txt")
    r = Report()
    r.line("Power density in the fuel: check of the hand calculation")
    r.kv("nuSf1, nuSf2", f"{f.nSf1:.6f}, {f.nSf2:.4f}", "", "cm^-1")
    r.table(["cell", "nuSf1 phi1", "nuSf2 phi2"],
            [[x[0], x[4], x[5]] for x in rows], ["s", ".5f", ".5f"])
    qa = sol.average(q, fuel_mask)
    r.kv("q(inner edge) / q(average)", q[i] / qa, ".3f")
    r.kv("q(outer edge) / q(average)", q[j] / qa, ".3f")
    r.kv("thermal share of q, inner edge",
         f.nSf2 * sol.phi2[i] / q[i], ".3f")
    r.kv("thermal share of q, fuel average", f.nSf2 * a2 / qa, ".3f")
    r.kv("peaking factor (max / average)", m["peaking"], ".3f")
    r.save("companion/ch10/expected/lesson_fg_power.txt")


def lesson_amps():
    """Inputs of lesson g-reflector: the reflector amplitudes of the slab
    a = 15 cm (T = 24.3 cm) at its own k, phi1(0) = 1."""
    f, refl = mats()
    t = thickness()
    r = Report()
    r.line("Slab a = 15 cm, T = 24.3 cm: reflector amplitudes (solver)")
    rows = []
    for name in ("water", "graphite"):
        rr = refl[name]
        k = model.slab_k(f, rr, 15.0, t)
        amp = model.slab_amplitudes(f, rr, 15.0, t, k)
        rows.append([name, k, amp["k1"], amp["k2"], amp["s_r"], amp["F"],
                     amp["G"], amp["phi2_a"]])
    r.table(["refl.", "k", "kappa1", "kappa2", "s_r", "F", "G",
             "phi2(a)"], rows,
            ["s", ".5f", ".5f", ".5f", "+.4f", ".4f", "+.4f", ".4f"])
    r.save("companion/ch10/expected/lesson_fg_amps.txt")


def main():
    lesson_amps()
    lesson_cyl()
    lesson_hrr()
    lesson_gap()
    lesson_power()


if __name__ == "__main__":
    main()
