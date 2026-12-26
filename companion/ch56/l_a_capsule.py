r"""The capsule once more, with air that can be compressed (lesson d-motion).
One-dimensional isothermal gas behind and in front of a moving capsule, finite volumes on two moving
grids, Rusanov flux; wall friction by Blasius, the loss K at the inlet (velocity head included), fixed
pressure at the outlet.  No air passes the capsule.  Compared with the rigid air column of l_pneu.
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_a_capsule.py"""
import math

import numpy as np

import common as c
import l_pneu as lp
from homayoun.report import Report

PNE = c.PNE
D, A, MU, P0 = c.D_TUBE, c.A_TUBE, c.MU, c.P0
a = math.sqrt(c.R * PNE["T_K"] / (c.M_AIR * 1e-3))          # isothermal sound speed: p = rho a^2
mcap = PNE["capsule_mass_g"] * 1e-3


def half(rho, u, mov, dx, wl, wr):
    """Fluxes of mass and momentum through the moving faces of one column; wl, wr are the end fluxes."""
    p = rho * a * a
    q = rho * u
    w = mov[1:-1]
    ml, mr = rho[:-1] * (u[:-1] - w), rho[1:] * (u[1:] - w)
    pl, pr = q[:-1] * (u[:-1] - w) + p[:-1], q[1:] * (u[1:] - w) + p[1:]
    s = np.maximum(np.abs(u[:-1] - w), np.abs(u[1:] - w)) + a
    fm = np.concatenate(([wl[0]], 0.5 * (ml + mr) - 0.5 * s * (rho[1:] - rho[:-1]), [wr[0]]))
    fp = np.concatenate(([wl[1]], 0.5 * (pl + pr) - 0.5 * s * (q[1:] - q[:-1]), [wr[1]]))
    return fm, fp


def run(L, dp_bar=PNE["dp_bar"], nb=80, nf=400, s0=0.3, cfl=0.8):
    """Trip of the capsule from s0 to L; returns time and the path [(x, v)]."""
    pin = P0 + dp_bar * 1e5
    Rb, Rf = np.full(nb, P0 / a / a), np.full(nf, P0 / a / a)
    ub, uf = np.zeros(nb), np.zeros(nf)
    s, v, t, path = s0, 0.0, 0.0, []
    while s < L - 0.05:
        dxb, dxf = s / nb, (L - s) / nf
        dt = cfl * min(dxb, dxf) / (a + max(abs(ub).max(), abs(uf).max(), v) + 1.0)
        # ends: inlet from the reservoir, capsule face behind, capsule face in front, open end
        ui, pi_ = max(ub[0], 0.0), Rb[0] * a * a
        for _ in range(4):
            pw = pin - PNE["k_loss"] * 0.5 * (pin / a / a) * ui * ui
            ui = max(0.0, ub[0] + (pw - pi_) / (Rb[0] * a))
        ri = pw / a / a
        pb = Rb[-1] * a * a + Rb[-1] * a * (ub[-1] - v)
        pf = Rf[0] * a * a + Rf[0] * a * (v - uf[0])
        uo = uf[-1] + (Rf[-1] * a * a - P0) / (Rf[-1] * a)
        ro = P0 / a / a
        movb, movf = np.linspace(0, v, nb + 1), np.linspace(v, 0, nf + 1)
        fmb, fpb = half(Rb, ub, movb, dxb, (ri * ui, ri * ui * ui + pw), (0.0, pb))
        fmf, fpf = half(Rf, uf, movf, dxf, (0.0, pf), (ro * uo, ro * uo * uo + P0))
        force = (pb - pf) * A
        fr = PNE["friction_N"]
        acc = (force - fr) / mcap if v > 0 or force > fr else 0.0
        s2 = s + v * dt
        new = []
        for rho, u, fm, fp, dx, dx2 in ((Rb, ub, fmb, fpb, dxb, s2 / nb), (Rf, uf, fmf, fpf, dxf, (L - s2) / nf)):
            m1 = rho * dx - dt * (fm[1:] - fm[:-1])
            q1 = rho * u * dx - dt * (fp[1:] - fp[:-1])
            r1, u1 = m1 / dx2, q1 / m1
            re = np.maximum(r1 * np.abs(u1) * D / MU, 1.0)
            f = np.where(re > 2300, 0.3164 * re ** -0.25, 64 / re)
            new += [r1, u1 / (1 + dt * f * np.abs(u1) / (2 * D))]
        Rb, ub, Rf, uf = new
        v = max(0.0, v + acc * dt)
        s, t = s2, t + dt
        path.append((s, v, t))
    return t, path


if __name__ == "__main__":
    r = Report()
    r.line("The capsule with compressible air against the rigid air column")
    r.kv("isothermal sound speed", a, ".0f", "m/s")
    r.kv("time of the news along 60 m at 343 m/s", 60 / 343.0, ".2f", "s")
    out = {}
    for L in (30.0, 60.0, 120.0):
        t, path = run(L)
        t2 = run(L, nb=40, nf=200)[0] if L == 60.0 else None
        x, v = np.array([p[0] for p in path]), np.array([p[1] for p in path])
        i = int(np.argmax(v[x < 8.0]))
        j = i + int(np.argmin(v[i:]))
        r.kv(f"L = {L:.0f} m: compressible time", t, ".2f", "s")
        if t2:
            r.kv("   half as many cells", t2, ".2f", "s")
        r.kv("   rigid column", lp.t_for_L(L), ".2f", "s")
        r.kv("   first maximum of the speed", v[i], ".0f", f"m/s at {x[i]:.1f} m")
        r.kv("   lowest speed after it", v[j], ".0f", f"m/s at {x[j]:.1f} m")
        r.kv("   speed at the end", v[-1], ".0f", "m/s")
        out[L] = t
        if L == 60.0:
            top = v[i]
    r.save(c.out("l_a_capsule"))
    c.publish(cap_t=out[60.0], cap_top=float(top))
