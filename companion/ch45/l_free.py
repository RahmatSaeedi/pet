"""Lesson d-free: free vibration, damped frequency, logarithmic decrement."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

mass, k = 2.0e5, 8.0e7
w = math.sqrt(k / mass)
z = 0.05
u0 = 0.010
wd = w * math.sqrt(1 - z * z)
r = Report()
r.kv("omega = sqrt(k/m)", w, ".4f", "rad/s")
r.kv("f = omega / 2 pi", w / 2 / math.pi, ".4f", "Hz")
r.kv("T = 2 pi / omega", 2 * math.pi / w, ".4f", "s")
r.kv("damped omega_d (zeta = 0.05)", wd, ".4f", "rad/s")
r.kv("omega_d / omega", wd / w, ".6f")
r.kv("critical damping 2 sqrt(k m)", 2 * math.sqrt(k * mass), ".4e", "N s/m")
r.kv("c for zeta = 0.05", 2 * z * math.sqrt(k * mass), ".4e", "N s/m")
r.line()


def u_exact(t):
    return u0 * math.exp(-z * w * t) * (math.cos(wd * t) + z * w / wd * math.sin(wd * t))


def rk4(t_end, n):
    h = t_end / n
    y = np.array([u0, 0.0])
    f = lambda y: np.array([y[1], -2 * z * w * y[1] - w * w * y[0]])
    for _ in range(n):
        k1 = f(y); k2 = f(y + 0.5 * h * k1); k3 = f(y + 0.5 * h * k2); k4 = f(y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y[0]


r.line("u(t) at t = 1 s: closed form against RK4 with n steps")
for n in (100, 200, 400):
    err = rk4(1.0, n) - u_exact(1.0)
    r.line(f"  n = {n:4d}: u = {rk4(1.0, n):+.9f}   error {err:+.2e}")
r.kv("closed form", u_exact(1.0), "+.9f", "m")
r.line()
# successive displacement peaks (v = 0 at t = n * 2 pi / wd for this start)
Td = 2 * math.pi / wd
peaks = [u_exact(j * Td) for j in range(0, 6)]
r.line("u at t = j Td, successive samples one damped period Td apart")
for j in range(0, 6):
    r.line(f"  j={j}: {peaks[j]*1000:9.5f} mm   ratio to previous {peaks[j]/peaks[j-1] if j else 1.0:8.5f}")
delta = math.log(peaks[0] / peaks[5]) / 5
r.kv("log decrement from j=0..5", delta, ".6f")
r.kv("2 pi z / sqrt(1 - z^2)", 2 * math.pi * z / math.sqrt(1 - z * z), ".6f")
r.kv("zeta recovered from delta", m.zeta_from_delta(delta), ".6f")
r.line()
r.line("cycles for the amplitude to fall to 10 percent: n = ln 10 / delta")
for zz in (0.005, 0.01, 0.02, 0.05, 0.10):
    dl = 2 * math.pi * zz / math.sqrt(1 - zz * zz)
    r.line(f"  zeta {zz:5.3f}: delta {dl:.4f}  n = {math.log(10)/dl:7.2f}")
r.line()
r.line("overdamped limit: zeta = 1 critical, response u0 (1 + w t) exp(-w t)")
r.kv("u(1 s) critical", u0 * (1 + w) * math.exp(-w), ".3e", "m")
r.save(c.out("l_free"))
c.publish(free_wd=wd, free_delta=delta, free_zeta=m.zeta_from_delta(delta), free_u1=u_exact(1.0),
          free_rk4=rk4(1.0, 400), free_f=w / 2 / math.pi)
