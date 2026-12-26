"""WE 32-3: argon-41 in an open beam tube, three apertures of Chapter 31."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
ar = data.nuclear()["ar40"]; air = data.nuclear()["air32"]
n40 = m.ar40_density(air["density_g_cm3"], air["mass_fraction"]["Ar"], ar["abundance_Ar40"]["value"],
                     data.nuclear()["atomic_weight"]["Ar"]["value"])
sig = ar["sigma_th_b"]["value"] * 1e-24
phi = c.ho(26, "position.reflector_pitch_4.phi2")
L = float(data.reg("ch31.beam")["tube_length_cm"])
lam = c.lam("Ar-41")
rows = []
# [start: solve]
for D in data.reg("ch31.beam")["aperture_cm"]:
    a = D / 2
    P = m.tube_production(n40, sig, phi, a, L)
    Pb = m.saturation_rate(n40, sig, phi, math.pi * a * a * L)
    rows.append([D, math.pi * a * a * L / 1e3, P, Pb,
                 P * (1 - math.exp(-lam * 3600)),
                 P / 1e6 * c.gamma_K("Ar-41")])
# [end: solve]
r.table(["D cm", "volume L", "P 1/s", "bound 1/s", "A(1 h) Bq", "uGy/h @1m sat"], rows,
        [".1f", ".2f", ".3e", ".3e", ".3e", ".2f"])
r.line("P = disc-source model: no wall return, axis flux over the section;")
r.line("bound = inlet flux over the whole volume (upper bound, 400x or more)")
r.line()
# closed-form limit: L >> a gives P -> n sigma pi a^2 (phi/2) (L - ... ) with
# sqrt(L^2 + a^2) - a ~ L - a for L >> a, so P ~ n sigma pi a^3 phi / 2
for D in data.reg("ch31.beam")["aperture_cm"]:
    a = D / 2
    P = m.tube_production(n40, sig, phi, a, L)
    r.kv(f"D = {D:g}: P / (n sigma pi a^3 phi / 2)", P / (n40 * sig * math.pi * a ** 3 * phi / 2), ".5f")
r.save(c.out("we3_ar41"))
