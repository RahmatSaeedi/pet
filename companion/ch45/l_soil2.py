"""Lesson g-ssi: period and damping of the soil switched on one at a time; the same without radiation."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

S = c.R("soil")
rho, nu, R_, H = S["rho_kg_m3"], S["nu"], S["radius_m"], S["depth_m"]
ms, T, h = S["m_struct_kg"], S["T_fixed_s"], S["h_eff_m"]
w = 2 * math.pi / T
k = ms * w * w
N = 60


def sa(acc, dt, W, z):
    return float(np.abs(m.sdof_fast(acc, dt, W, z)[0]).max()) * W * W / c.G


def case(vs, radiate=True):
    G = m.soil_G(rho, vs)
    ks, kth = m.k_horizontal(G, R_, H), m.k_rocking(G, nu, R_, H)
    mf = .05 * ms
    if radiate:
        cs, cth = rho * vs * math.pi * R_ ** 2, rho * math.sqrt(m.constrained_modulus(G, nu) / rho) * math.pi * R_ ** 4 / 4
    else:                                    # five percent damping in the soil springs, no waves
        W1 = 2 * math.pi / m.period_ssi(T, k, h, ks, kth)
        cs, cth = 2 * .05 * ks / W1, 2 * .05 * kth / W1
    f, z = m.complex_modes(*m.ssi_matrices(ms, mf, mf * R_ ** 2 / 2, h, k, 2 * .05 * ms * w, ks, cs, kth, cth))
    return 2 * math.pi * f, z


t, a, dt = c.motion()
recs = [a] + [c.motion(None, 7000 + i)[1] for i in range(1, N + 1)]
fix = np.array([sa(x, dt, w, .05) for x in recs])
r = Report()
r.line("Sa over Sa of the fixed base: record of the chapter | mean of 60 records")
r.line("Vs     zeta   both         period only  damping only")
for vs in S["vs_cases_m_s"]:
    W, z = case(vs)
    W2, z2 = case(vs, False)
    q = [np.array([sa(x, dt, *p) for x in recs]) / fix for p in ((W, z), (W, .05), (w, z), (W2, z2))]
    r.line(f"{vs:4.0f} {z:6.4f}  " + "  ".join(f"{x[0]:5.3f} {x[1:].mean():5.3f}" for x in q[:3]) )
    r.line(f"       no waves, zeta soil 0.05: {z2:6.4f} {q[3][0]:5.3f} {q[3][1:].mean():5.3f}  above 1: {(q[3][1:] > 1).mean():5.3f}")
r.line()
r.line("lowest frequency at which the layer sends waves away, Vs / 4H (Hz)")
for vs in S["vs_cases_m_s"]:
    r.line(f"  {vs:4.0f}: {vs / 4 / H:5.1f}   structure on the soil {case(vs)[0] / 2 / math.pi:5.2f}")
r.line()
r.line("displacement Sd over fixed base, Vs 400")
W, z = case(400.0)
q = np.array([sa(x, dt, W, z) for x in recs]) / fix * (w / W) ** 2
r.line(f"  record {q[0]:.3f}   mean {q[1:].mean():.3f}")
for v in (300.0, 400.0):
    W3, z3 = case(v)
    r.line(f"  Vs {v:.0f}: {W3 / 2 / math.pi:.3f} Hz, damping {z3:.4f}")
Wa, za = case(300.0)
q = np.array([sa(x, dt, Wa, za) / sa(x, dt, W, z) for x in recs])
r.line(f"300 over 400 m/s: force {q[0]:.3f}, mean {q[1:].mean():.3f}; displacement {q[0] * (W / Wa) ** 2:.3f} mean {q[1:].mean() * (W / Wa) ** 2:.3f}")
r.line("very stiff structure (0.05 s) moved to 0.10 s, damping 5 percent: Sa ratio")
q = np.array([sa(x, dt, 2 * math.pi / .10, .05) / sa(x, dt, 2 * math.pi / .05, .05) for x in recs])
r.line(f"  record {q[0]:.3f}   mean {q[1:].mean():.3f}")
r.save(c.out("l_soil2"))
