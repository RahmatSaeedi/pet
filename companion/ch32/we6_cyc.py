"""WE 32-6: cyclotron neutron rate and vault flux, with the albedo spread."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
I = c.ho(28, "yield.O18.F-18.18to3MeV.beam_current") * 1e-6
Y = c.ho(28, "yield.O18.F-18.after_foil.per_proton")
nb = int(c.reg("cyclotron_beam")["n_beams"])
e = 1.602176634e-19
# [start: chain]
Np = I / e                                    # protons per second
S1 = Y * Np                                   # neutrons per second, one target
S = nb * S1
# [end: chain]
v = c.reg("vault")
A = 2 * (6 * 5 + 6 * 3 + 5 * 3) * 1e4         # cm2 from the 6 x 5 x 3 m interior
r.kv("protons per second", Np, ".4e", "1/s")
r.kv("neutrons per second, two targets", S, ".4e", "1/s")
r.kv("wall area, 6 x 5 x 3 m", A, ".4e", "cm2")
l33 = c.load(33, "l_neutron")
rows = []
# [start: wet]
for h in (l33.H_NIST, 0.010, 0.005):                # hydrogen of the concrete, mass fraction
    con = l33.slow_case(l33.concrete_fractions(h), 2.30)
    al = m.thermal_albedo(con["D"], con["kappa"])
    p = m.slow_return(con["sig_r"], con["D"], con["kappa"])
    rows.append([100 * h, con["kappa"], al, p, 4 * p / (1 - al), m.room_flux(S, A, al, p)])
# [end: wet]
r.table(["H %", "kappa", "albedo", "p", "c", "phi_th n/cm2/s"], rows,
        [".1f", ".4f", ".3f", ".3f", ".2f", ".3e"])
r.kv("measured c 1.33 to 2.80: flux from", 1.33 * S / A, ".2e", "n/(cm2 s)")
r.kv("  to", 2.80 * S / A, ".2e", "n/(cm2 s)")
r.kv("uncollided 1 m from one target", S1 / (4 * math.pi * 1e4), ".3e", "n/(cm2 s)")
r.save(c.out("we6_cyc"))
