"""Lessons j: neutrons of the cyclotron targets, the slow flux they leave in a
closed concrete room, and what that flux makes. Beam and yield are READ from
Chapter 28 (IAEA recommended cross section), the constants of the concrete
from Chapter 33."""
import math

import common as c
import model as m
from homayoun import data

m28 = c.load(28, "model")
r = c.Report()
e = 1.602176634e-19
I = c.ho(28, "yield.O18.F-18.18to3MeV.beam_current") * 1e-6        # A
Yfoil = c.ho(28, "yield.O18.F-18.after_foil.per_proton")
Ein = c.ho(28, "yield.O18.F-18.after_foil.energy_in")
pps = I / e
r.kv("beam current per target (Ch 28 key)", I * 1e6, ".1f", "uA")
r.kv("protons per second", pps, ".4e", "1/s")
# [start: n]
S_one = Yfoil * pps                    # one (p,n) reaction = one neutron
# [end: n]
r.kv("F-18 per proton, after one foil (Ch 28)", Yfoil, ".4e")
r.kv("neutrons per second, one target", S_one, ".4e", "1/s")
nb = int(c.reg("cyclotron_beam")["n_beams"])
S = nb * S_one
r.kv("two simultaneous targets", S, ".4e", "1/s")
nubar = float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])
r.kv("reactor core births / this", c.ho(27, "fission.rate_per_MW") * 10 * nubar / S, ".3e")

# neutron energies: weight sigma/S along the slowing-down path of the proton
ME = data.mass_excess
Q = ME("O-18") + ME("H-1") - ME("n") - ME("F-18")
mO, mp = 17.9991610, 1.00727647
Tth = -Q * (1 + mp / mO + abs(Q) / (2 * mO * 931.494))
tab = m28.sigma_table("O-18(p,n)F-18", Tth)
s = m28.s_of("water", "pstar")


def En(Ep):                           # mean lab energy for isotropic CM emission
    Tcm = Ep * 18.0 / 19.0
    return (Tcm + Q) * 18.0 / 19.0 + Ep / 361.0


n = 4000
h = (Ein - 3.0) / n
w = [m28.interp(3.0 + k * h, *tab) / s(3.0 + k * h) for k in range(n + 1)]
Es = [3.0 + k * h for k in range(n + 1)]
mean_En = sum(wi * En(Ei) for wi, Ei in zip(w, Es)) / sum(w)
r.kv("Q-value 18O(p,n)18F", Q, ".4f", "MeV")
r.kv("exact threshold", Tth, ".4f", "MeV")
r.kv("proton energy entering the water", Ein, ".3f", "MeV")
r.kv("mean neutron energy, yield-weighted", mean_En, ".2f", "MeV")
r.kv("largest neutron energy, 0 degrees",
     En(Ein) + 2 * math.sqrt(Ein * (Ein * 18 / 19 + Q) * 18 / 19) / 19, ".2f", "MeV")
r.kv("fast flux 1 m from one target, uncollided", S_one / (4 * math.pi * 1e4), ".3e", "n/(cm2 s)")
r.line()
# ---- the room
a, b, hz = [float(x) * 100.0 for x in c.reg("vault")["interior_m"]]
A = 2 * (a * b + a * hz + b * hz)
l33 = c.load(33, "l_neutron")
con = l33.slow_case(l33.concrete_fractions(l33.H_NIST), float(c.reg("vault")["concrete_density"]))
D, kap, sR = con["D"], con["kappa"], con["sig_r"]
r.line("concrete of Chapter 33 (NIST composition, 2.2 % hydrogen by weight)")
r.kv("Sigma_R", sR, ".4f", "1/cm")
r.kv("D of slow neutrons", D, ".3f", "cm")
r.kv("kappa", kap, ".4f", "1/cm")
al = m.thermal_albedo(D, kap)
p = m.slow_return(sR, D, kap)
r.kv("slow albedo of the wall", al, ".3f")
r.kv("slow neutrons given back per fast neutron", p, ".3f")
r.kv("vault wall area", A / 1e4, ".1f", "m2")
phi_v = m.room_flux(S, A, al, p)
r.kv("thermal flux from the balance", phi_v, ".3e", "n/(cm2 s)")
r.kv("coefficient c = phi A / S of the balance", phi_v * A / S, ".2f")
r.kv("ceiling, every neutron slow in the room", m.room_flux(S, A, al), ".3e")
rt = data.nuclear()["room_thermal"]
r.line()
r.line("published c, concrete rooms (Ishikawa et al. 1989): measured, calculated")
r.table(["source energy", "measured", "ANISN", "our c / measured"],
        [[k, rt["measured"][k], rt["calculated_ANISN"][k], phi_v * A / S / rt["measured"][k]] for k in rt["measured"]],
        ["", ".2f", ".2f", ".1f"])
r.kv("flux with the measured c = 1.33", 1.33 * S / A, ".2e")
r.kv("flux with the measured c = 2.80", 2.80 * S / A, ".2e")
r.line()
# ---- what the slow flux makes
air = data.nuclear()["air32"]
ar = data.nuclear()["ar40"]
V = a * b * hz
n40 = m.ar40_density(air["density_g_cm3"], air["mass_fraction"]["Ar"], ar["abundance_Ar40"]["value"],
                     data.nuclear()["atomic_weight"]["Ar"]["value"])
P = m.saturation_rate(n40, ar["sigma_th_b"]["value"] * 1e-24, phi_v, V)
r.kv("vault air volume", V / 1e6, ".1f", "m3")
r.kv("Ar-41 production in the vault air", P, ".3e", "1/s")
bp = c.reg("cyclotron_beam")
hrs = float(bp["hours_per_day"]) * float(bp["days_per_week"]) * 50
r.kv("beam-on hours per year (teaching)", hrs, ".0f", "h")
nx = data.nuclear()["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"] * 1e-24
atoms_g = m.N_A / data.nuclear()["atomic_weight"]["Co"]["value"]
Aco = atoms_g * nx * phi_v * hrs * 3600 * c.lam("Co-60")     # lam t << 1: A = N R lam t
r.kv("Co-60 per gram of Co after one beam year", Aco, ".3e", "Bq/g")
r.kv("  per gram of steel at 0.01 % Co by mass", Aco * 1e-4, ".3e", "Bq/g")
r.line()
# ---- photon sources left when the beam stops
tgt = c.ho(28, "yield.O18.F-18.after_foil.EOB_1h_50uA_per_target") * 1e3        # MBq
co58 = c.ho(29, "activation.Havar.Co58_after_year")
co57 = c.ho(29, "activation.Havar.Co57_after_year")
r.line("photon sources left when the beam stops, uGy/h at 1 m, bare point")
rows = []
for t in (0.0, 1.0, 6.0, 12.0, 24.0, 72.0, 720.0):
    f = lambda q, A0: A0 * math.exp(-c.lam(q) * t * 3600) * c.gamma_K(q)
    rows.append([t, 2 * f("F-18", tgt), f("Ar-41", P / 1e6), f("Co-58", co58) + f("Co-57", co57)])
r.table(["hours", "F-18, two targets", "Ar-41, sealed room", "window foil"], rows,
        [".0f", ".3e", ".3e", ".3e"])
r.kv("Gamma_K Co-58", c.gamma_K("Co-58"), ".4f")
r.kv("Gamma_K Co-57", c.gamma_K("Co-57"), ".4f")
r.line("F-18: 1 h at 50 uA on each target, still in the water; Ar-41: saturated;")
r.line("foil: Co-58 and Co-57 of one Havar foil after a year (Chapter 29)")
foil2 = lambda n: math.log(2 * tgt * c.gamma_K("F-18") / (n * (co58 * c.gamma_K("Co-58") + co57 * c.gamma_K("Co-57")))) / c.lam("F-18") / 3600
r.kv("F-18 equals one foil after", foil2(1), ".1f", "h")
r.kv("F-18 equals two foils after", foil2(2), ".1f", "h")
r.kv("Ar-41 share after one hour of beam", 1 - math.exp(-c.lam("Ar-41") * 3600), ".3f")
r.kv("F-18, two targets, 1 h of beam", 2 * tgt * 1e6, ".2e", "Bq")
r.kv("Ar-41 activity share with one air change per hour", c.lam("Ar-41") * 3600 / (c.lam("Ar-41") * 3600 + 1.0), ".3f")
yr = math.exp(-c.lam("Co-60") * 31557600.0)
r.kv("Co-60 after ten equal years / first year", sum(yr ** k for k in range(10)), ".2f")
r.line()
# ---- what the air itself does to slow neutrons
nb = data.nuclear()["air_neutron_b"]
aw_, mf = data.nuclear()["atomic_weight"], air["mass_fraction"]
N_ = lambda e: air["density_g_cm3"] * mf[e] * m.N_A / {"N": 14.007, "O": 15.999}[e] * 1e-24
St = sum(N_(e) * (nb[e]["s"] + nb[e]["a"]) for e in ("N", "O"))
Sa_air = sum(N_(e) * nb[e]["a"] for e in ("N", "O"))
r.kv("mean free path of slow neutrons in air", 1 / St / 100, ".1f", "m")
r.kv("nitrogen absorption / argon capture in air", N_("N") * nb["N"]["a"] / (n40 * ar["sigma_th_b"]["value"] * 1e-24), ".0f")
loss_w = (1 - al) / 4 * A                               # wall: (1 - albedo) phi/4 per cm2
# the wall data are averages over the Maxwell spectrum; the 1/v absorption of air is lowered the same way
r.kv("absorbed in the room air / lost to the walls", Sa_air * V * math.sqrt(math.pi) / 2 / loss_w, ".3f")
if __name__ == "__main__":
    r.save(c.out("l_h_cyc"))
