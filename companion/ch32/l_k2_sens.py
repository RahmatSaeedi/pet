"""Lesson k2: how much each input moves each source term. Local elasticity
E = d ln(output) / d ln(input), by a central difference of +-1 %, for the
five source terms of the chapter. The inputs are the chapter's own."""
import math
import numpy as np
import common as c
import model as m
from homayoun import data

r = c.Report()
Es, sg = c.o16np()
E, chi = c.pfns()
lam16 = c.lam("N-16")
phi_g1 = float(data.reg("hrr_anl.flux_leu_bol")[0])
sig = m.spectrum_average(Es, sg, E, chi, E_lo=5.531e-3)
rho = float(data.reg("hyd20.anl_th_10mw")["rho"]) * 1e-3
nO0 = rho * m.N_A / 18.01528
tc0 = float(data.reg("hrr.active_height")) / 10.0 / (float(data.reg("hyd20.anl_th_10mw")["v_ms"]) * 100.0)
nn = data.nuclear()
n40 = m.ar40_density(nn["air32"]["density_g_cm3"], nn["air32"]["mass_fraction"]["Ar"],
                     nn["ar40"]["abundance_Ar40"]["value"], nn["atomic_weight"]["Ar"]["value"])
sAr = nn["ar40"]["sigma_th_b"]["value"] * 1e-24
phi_in = c.ho(26, "position.reflector_pitch_4.phi2")
mu_w = c.printed_col("companion/ch02/expected/photons.txt", "water", 3)
Rt = float(c.reg("patient")["torso_radius_cm"])
Gf = c.gamma_K("F-18")


# [start: models]
def n16(phi, s, tc, n):
    return m.n16_activity_conc(n, phi * s * 1e-24, lam16, tc)


def ar41(phi, s, a, L, n):
    return m.tube_production(n, s, phi, a, L)


def vault(S, A, D, kappa, sR):
    return m.room_flux(S, A, m.thermal_albedo(D, kappa), m.slow_return(sR, D, kappa))


def patient(A0, mu, R, t_min):
    return (A0 * math.exp(-c.lam("F-18") * t_min * 60)
            * m.uniform_cylinder_escape(mu, R) * Gf)
# [end: models]


def elast(f, args, k, h=0.01):
    up = list(args)
    dn = list(args)
    up[k] *= 1 + h
    dn[k] *= 1 - h
    return (math.log(f(*up)) - math.log(f(*dn))) / (math.log(1 + h) - math.log(1 - h))


hc = "companion/ch32/expected/l_h_cyc.txt"
S0 = c.printed(hc, "two simultaneous targets")
A0v = c.printed(hc, "vault wall area") * 1e4
l33 = c.load(33, "l_neutron")
con = l33.slow_case(l33.concrete_fractions(l33.H_NIST), float(c.reg("vault")["concrete_density"]))
cases = [
    ("N-16 at the core exit", n16, [phi_g1, sig, tc0, nO0],
     ["flux E>5.5 keV", "<sigma> of the spectrum", "transit time", "O atoms"]),
    ("Ar-41 production", ar41, [phi_in, sAr, 3.0, 600.0, n40],
     ["inlet flux", "sigma Ar-40", "aperture radius", "tube length", "Ar-40 atoms"]),
    ("vault thermal flux", vault, [S0, A0v, con["D"], con["kappa"], con["sig_r"]],
     ["neutron rate", "wall area", "D of the concrete", "kappa of the concrete", "Sigma_R of the concrete"]),
    ("patient kerma at 1 m", patient, [250.0, mu_w, Rt, 60.0],
     ["activity", "mu of water", "torso radius", "time after injection"]),
]
tab = []
for name, f, args, labs in cases:
    r.line(name)
    rows = []
    for k, lab in enumerate(labs):
        e = elast(f, args, k)
        up = list(args)
        up[k] *= 1.01
        rows.append([lab, e, 100 * (f(*up) / f(*args) - 1)])
        tab.append((name, lab, e))
    r.table(["input", "elasticity", "+1% gives %"], rows, ["", ".3f", ".2f"])
    r.line()
# photon power of a spent element against the cooling time (printed table, lesson g)
t = {"100 d": 100.0, "1 a": 365.25, "10 a": 3652.5}
gs = "companion/ch32/expected/l_g_spent.txt"
p = {k: c.printed_col(gs, k, 2) for k in ("100 d", "1 a", "10 a")}
r.kv("spent element, slope d ln P/d ln t, 100 d to 1 a",
     math.log(p["1 a"] / p["100 d"]) / math.log(t["1 a"] / t["100 d"]), ".3f")
r.kv("spent element, slope d ln P/d ln t, 1 a to 10 a",
     math.log(p["10 a"] / p["1 a"]) / math.log(t["10 a"] / t["1 a"]), ".3f")
np.savetxt(c.ROOT + "/diagrams/data/ch32-sens.csv",
           np.array([[i, e] for i, (_, _, e) in enumerate(tab)]),
           delimiter=",", header="i,elasticity", comments="", fmt="%.5g")
r.save(c.out("l_k2_sens"))
