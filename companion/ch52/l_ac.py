"""Lesson c-ac: sinusoid, RMS, phasor and impedance."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
f = c.GRID["f_Hz"]
V = 230.0
# [start: solve]
R_, L_ = 10.0, 0.0318            # ohm, henry
Z = m.impedance_rl(R_, L_, f)
I = V / Z                        # RMS phasor, voltage phasor at angle 0
S = m.complex_power(V, I)
# [end: solve]
r.kv("angular frequency w", 2 * math.pi * f, ".3f", "rad/s")
r.kv("reactance X_L = w L", Z.imag, ".3f", "ohm")
r.kv("|Z|", abs(Z), ".3f", "ohm")
r.kv("angle of Z", math.degrees(math.atan2(Z.imag, Z.real)), ".2f", "deg")
r.kv("|I| (RMS)", abs(I), ".3f", "A")
r.kv("angle of I", math.degrees(math.atan2(I.imag, I.real)), ".2f", "deg")
r.kv("P = Re S", S.real, ".1f", "W")
r.kv("Q = Im S", S.imag, ".1f", "var")
r.line()
T = 1.0 / f
rms = m.rms_numeric(lambda t: math.sqrt(2) * V * (
    __import__("numpy").cos(2 * math.pi * f * t)), T)
r.kv("RMS of 325.27 V peak, numeric", rms, ".4f", "V")
r.kv("peak / sqrt 2", math.sqrt(2) * V / math.sqrt(2), ".4f", "V")
r.save(c.out("l_ac"))
