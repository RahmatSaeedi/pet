"""Small tests behind three sentences: damping and duration, the 8 Hz box of example 3, the two rules of ductility, step size."""
import math

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import Report

r = Report()
P = dict(c.R("ground_motion"))
TS = (.2, .3, .5, 1.0)


def sd(acc, dt, T, z):
    return float(np.abs(m.sdof_fast(acc, dt, 2 * math.pi / T, z)[0]).max())


r.line("response at damping 0.02 over 0.05, mean over T 0.2 .. 1 s, 12 records each")
for L in (20.0, 60.0, 300.0):
    p = dict(P, duration_s=L, t_flat_s=L / 2)
    q = []
    for i in range(12):
        t, a = m.synth_motion(p, 1.0, 100 + i)
        q += [sd(a, p["dt_s"], T, .02) / sd(a, p["dt_s"], T, .05) for T in TS]
    r.line(f"  record {L:5.0f} s: {np.mean(q):.3f}")
r.kv("square root of 2.5", math.sqrt(2.5), ".3f")
r.line()

r.line("example 3: 8 Hz box on floor 2, fed by one mode of the floor at a time")
t, a, dt = c.motion()
M, K = c.bldg3()
w, ph = m.modes(M, K)
g, _ = m.participation(M, ph)
q, st = [], []
for i in range(3):
    x = g[i] * ph[1, i] * m.abs_acc(a, dt, w[i], s.ZS)
    y = s.peak(x, dt, 8.0, .03)
    T = m.transmissibility(w[i] / 2 / math.pi / 8.0, .03)
    q.append(y)
    st.append(T * s.pga(x))
    r.line(f"  mode {i + 1}: floor {s.pga(x):.4f} g   steady {T * s.pga(x):.3f} g   time stepping {y:.3f} g")
r.kv("root of squares, steady values", math.sqrt(sum(x * x for x in st)), ".3f", "g")
r.kv("root of squares, time stepping", math.sqrt(sum(x * x for x in q)), ".3f", "g")
r.kv("full time stepping", s.peak(c.floor_acc(a, dt)[1], dt, 8.0, .03), ".3f", "g")
r.line()

r.line("ductility demand: the two simple rules and the program")
D = c.R("ductility")
r.line("   T s   R   mu=R   (R^2+1)/2   program")
for T in (.1, .3, 1.0):
    W = 2 * math.pi / T
    el = sd(a, dt, T, .05)
    for R in (2.0, 4.0):
        o = m.ep_peak(a, dt, W, .05, W * W * el / R)
        u = o[0] if isinstance(o, tuple) else o
        r.line(f"  {T:4.1f} {R:4.0f} {R:6.1f} {(R * R + 1) / 2:9.1f} {u / el * R:10.2f}")
r.line()
r.line("largest pseudo-acceleration, velocity, displacement; damping 0.05")
Ts = np.logspace(math.log10(.02), math.log10(4), 220)
S = np.array([sd(a, dt, T, .05) for T in Ts])
for n, y in (("Sa", S * (2 * math.pi / Ts) ** 2 / c.G), ("Sv", S * 2 * math.pi / Ts), ("Sd", S)):
    r.line(f"  {n}: {y.max():.3f} at T {Ts[int(y.argmax())]:.2f} s")
r.save(c.out("l_why"))
