"""Lesson d-shaking: moment magnitude, a synthetic accelerogram and its response spectrum.

The accelerogram is a random-phase sum of sinusoids with a Brune-type spectrum
(teaching signal, register A-831); the oscillator is solved by Newmark's method and
checked against the exact steady-state amplitude of a sinusoidal base motion.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

OS = c.OSC


def accelerogram():
    rng = np.random.default_rng(OS["seed"])
    dt, dur = OS["dt_s"], OS["duration_s"]
    t = np.arange(0.0, dur, dt)
    f = np.linspace(OS["f_lo_hz"], OS["f_hi_hz"], 300)
    amp = f * f / (1.0 + (f / OS["fc_hz"]) ** 2) * np.exp(-math.pi * 0.04 * f)
    ph = rng.uniform(0, 2 * math.pi, len(f))
    a = np.zeros_like(t)
    for fk, ak, pk in zip(f, amp, ph):
        a += ak * np.sin(2 * math.pi * fk * t + pk)
    tp = 4.0
    a *= (t / tp) * np.exp(1.0 - t / tp)
    a *= OS["pga_g"] / np.abs(a).max()
    return t, a


def main():
    r = Report()
    r.line("moment magnitude: M0 = 10^(1.5 M + 9.1) N m")
    rows = []
    for mm in (5.0, 6.0, 7.0, 8.0):
        rows.append([mm, float(m.moment_of(mm)), float(m.moment_of(mm) / m.moment_of(5.0))])
    r.table(["M", "M0 [N m]", "M0/M0(5)"], rows, [".1f", ".3e", ".4g"])
    r.line(f"one magnitude unit = factor {10 ** 1.5:.4f} in moment; two = {10 ** 3:.0f}")
    r.line()
    dt = OS["dt_s"]
    # exact steady-state check of the oscillator
    r.line("Newmark against the exact steady-state amplitude, T = 1 s, zeta = 0.05")
    ts = np.arange(0.0, 40.0, dt)
    rows = []
    worst = 0.0
    for rr in (0.5, 1.0, 2.0):
        w = 2 * math.pi / 1.0
        acc = np.sin(rr * w * ts)
        u = m._newmark(acc, dt, 1.0, 0.05, True)
        num = w * w * float(np.abs(u[len(u) // 2:]).max())
        ex = 1.0 / math.sqrt((1 - rr * rr) ** 2 + (2 * 0.05 * rr) ** 2)
        worst = max(worst, abs(num / ex - 1))
        rows.append([rr, ex, num, num / ex - 1])
    r.table(["r=Om/w", "exact", "Newmark", "rel diff"], rows, [".1f", ".5f", ".5f", ".2e"])
    c.publish(newmark_worst_rel=worst)
    r.line()
    t, a = accelerogram()
    r.line(f"synthetic accelerogram: {len(t)} samples, dt = {dt} s, PGA = {np.abs(a).max():.3f} g")
    periods = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 2.0, 4.0]
    sa = [m.newmark_peak(a, dt, T, OS["zeta"]) for T in periods]
    r.table(["T [s]", "SA [g]", "SA/PGA"], [[T, s, s / np.abs(a).max()] for T, s in zip(periods, sa)],
            [".2f", ".4f", ".3f"])
    pk = int(np.argmax(sa))
    r.line(f"largest ordinate at T = {periods[pk]} s; SA/PGA = {sa[pk] / np.abs(a).max():.2f}")
    c.publish(osc_sa_max_over_pga=sa[pk] / float(np.abs(a).max()), osc_T_at_max=periods[pk])
    Tg = np.logspace(math.log10(0.05), math.log10(4.0), 40)
    sag = [m.newmark_peak(a, dt, T, OS["zeta"]) for T in Tg]
    r.save(c.out("l_shaking"))


if __name__ == "__main__":
    main()
