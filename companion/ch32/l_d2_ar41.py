"""Lesson d2: argon-41 made in the air of an open beam tube (and a bound)."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
ar = data.nuclear()["ar40"]
air = data.nuclear()["air32"]
sig = ar["sigma_th_b"]["value"] * 1e-24
th = ar["abundance_Ar40"]["value"]
MAr = data.nuclear()["atomic_weight"]["Ar"]["value"]      # Ch 23 overlay, CIAAW
# [start: density]
n40 = m.ar40_density(air["density_g_cm3"], air["mass_fraction"]["Ar"], th, MAr)
# [end: density]
r.kv("air density (NIST)", air["density_g_cm3"], ".6f", "g/cm3")
r.kv("argon mass fraction", air["mass_fraction"]["Ar"], ".6f")
r.kv("Ar-40 atoms per cm3 of air", n40, ".4e")
r.kv("sigma_th Ar-40(n,gamma) (Atlas)", sig * 1e24, ".3f", "b")
r.kv("macroscopic Sigma, Ar-40 in air", n40 * sig, ".4e", "1/cm")
beam = data.reg("ch31.beam")
L = float(beam["tube_length_cm"])
D = float(beam["aperture_cm"][int(c.reg("ar41_tube")["aperture_index"])])
a = D / 2
phi = c.ho(26, "position.reflector_pitch_4.phi2")
r.kv("tube length L (Ch 31)", L, ".0f", "cm")
r.kv("tube diameter (Ch 31)", D, ".1f", "cm")
r.kv("flux at the tube inlet (Ch 26 key)", phi, ".4e", "n/(cm2 s)")
r.line()
rows = [[z, m.disc_axis_flux(phi, a, z) / phi] for z in (0.0, 3.0, 10.0, 30.0, 100.0, 300.0, 600.0)]
r.table(["z cm", "phi(z)/phi_in"], rows, [".0f", ".4e"])
P = m.tube_production(n40, sig, phi, a, L)
Pb = m.saturation_rate(n40, sig, phi, math.pi * a * a * L)
lam = c.lam("Ar-41")
r.line()
r.kv("Ar-41 produced per second (disc model)", P, ".4e", "1/s")
r.kv("bound: inlet flux over the whole tube", Pb, ".4e", "1/s")
r.kv("bound / model", Pb / P, ".1f")
r.kv("half-life Ar-41 (ENDF/B-VIII.0)", c.nuc()["Ar-41"]["half_life_s"] / 60, ".2f", "min")
r.kv("saturation activity A_sat = P", P, ".4e", "Bq")
for lab, t in (("after 1 h", 3600.0), ("after 6 h", 21600.0)):
    r.kv("activity " + lab, P * (1 - math.exp(-lam * t)), ".4e", "Bq")
r.kv("Gamma_K Ar-41", c.gamma_K("Ar-41"), ".4f", "uGy m2/(MBq h)")
r.kv("kerma at 1 m, saturated, point source", P / 1e6 * c.gamma_K("Ar-41"), ".4e", "uGy/h")
r.save(c.out("l_d2_ar41"))
