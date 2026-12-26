"""Lessons f-fibre, f-df, f-iodine."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

F, CH, IO = c.R("filter"), c.R("chain"), c.R("iodine")

# ------------------------------------------------------------------ f-fibre
r = Report()
Ku = m.kuwabara(F["solidity"])
U, df = F["face_velocity_cm_s"] * 1e-2, F["d_fibre_um"] * 1e-6
r.kv("Kuwabara factor Ku (solidity 0.05)", Ku, ".5f")
r.kv("mean gap between fibres, d_f sqrt(pi/4a) - d_f", F["d_fibre_um"] * (math.sqrt(math.pi / (4 * F["solidity"])) - 1), ".3f", "um")
S = 4 * F["solidity"] * F["thickness_mm"] * 1e-3 / (math.pi * df * (1 - F["solidity"]))
r.kv("fibre share S = 4 a t / (pi d_f (1-a))", S, ".3f")
r.line()
r.line("hand case, particle 0.20 um:")
d = 0.2
D = m.particle_diffusivity(d, F["T_K"], 1.81e-5, F["mean_free_path_um"])
Pe = U * df / D
E4 = m.single_fibre(d, F)
E = sum(E4)
P02 = m.penetration(E, F)
r.kv("Cunningham factor", m.cunningham(d, F["mean_free_path_um"]), ".4f")
r.kv("diffusivity D", D, ".4e", "m2/s")
r.kv("Peclet number U d_f / D", Pe, ".2f")
for nm, x in zip(("diffusion", "interception", "impaction", "interception while diffusing"), E4):
    r.kv("E " + nm, x, ".5f")
r.kv("E single fibre", E, ".5f")
r.kv("exponent S E", S * E, ".4f")
r.kv("penetration P", P02, ".4e")
r.line()
r.line("  d_p (um)   E_D      E_R      E_I      E_DR     E        P")
for dd in (0.02, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0):
    x = m.single_fibre(dd, F)
    r.line(f"  {dd:6.3f} " + " ".join(f"{v:8.5f}" for v in x) + f" {sum(x):8.5f}  {m.filter_P(dd, F):8.2e}")
ds = np.exp(np.linspace(math.log(0.03), math.log(1.0), 4000))


def worst(G):
    v = np.array([m.filter_P(x, G) for x in ds])
    i = int(v.argmax())
    return ds[i], v[i]


w0 = worst(F)
w2, w3 = worst(dict(F, face_velocity_cm_s=2 * F["face_velocity_cm_s"])), worst(dict(F, thickness_mm=F["thickness_mm"] / 2))
wk = worst(dict(F, d_fibre_um=1.9, solidity=0.05, thickness_mm=0.53, face_velocity_cm_s=5.0))
for nm, w in (("base", w0), ("double velocity", w2), ("half thickness", w3), ("published medium", wk)):
    r.line(f"{nm}: size {w[0]:.4f} um, P {w[1]:.4e}, kept {1 - w[1]:.6f}")
r.kv("without the last two terms: worst P", max(m.penetration(sum(m.single_fibre(x, F)[:2]), F) for x in ds), ".3e")
r.save(c.out("l_f_fibre"))
c.publish(fib_Ku=Ku, fib_D=D, fib_Pe=Pe, fib_E=E, fib_P03=m.filter_P(0.3, F), fib_P02=P02, fib_S=S, fib_mpps=w0[0], fib_Pmax=w0[1],
          fib_Pmax_v2=w2[1], fib_Pmax_half=w3[1])

# ------------------------------------------------------------------ f-df
r = Report()
Pn = 1.0 / CH["DF_hepa_nominal"]
b = CH["bypass_fraction"]
beta = CH["p_ccf_beta"]
Peff = b + (1 - b) * Pn
r.kv("nominal penetration 1/DF", Pn, ".3e")
r.kv("bypass fraction b", b, ".3e")
r.kv("effective penetration b + (1-b)/DF", Peff, ".4e")
r.kv("effective DF", 1 / Peff, ".2f")
r.kv("loss against the nominal DF (base: nominal)", 1 / Peff / CH["DF_hepa_nominal"] - 1, ".4f")
# two stages in series
Pser = Peff ** 2
r.kv("two stages, independent, each with its own bypass", Pser, ".4e")
r.kv("DF of the pair", 1 / Pser, ".4e")
r.kv("ideal pair (no bypass) 1/DF^2", Pn ** 2, ".4e")
r.kv("DF ratio effective / ideal", (1 / Pser) / (1 / Pn ** 2), ".5f")
# common-cause mixing: with probability beta the second stage adds nothing
Pccf = (1 - beta) * Pser + beta * Peff
r.kv("beta (probability the second stage is useless)", beta, ".3f")
r.kv("expected penetration (1-beta) P1 P2 + beta P1", Pccf, ".4e")
r.kv("expected DF", 1 / Pccf, ".4e")
r.kv("DF ratio expected / independent", (1 / Pccf) / (1 / Pser), ".5f")
# chain: cell prefilter 10, HEPA, iodine
chain = [("cell prefilter", CH["DF_cell_prefilter"]), ("HEPA", CH["DF_hepa_nominal"]), ("iodine bed", CH["DF_iodine_nominal"])]
tot = 1.0
for nm, df_ in chain:
    tot *= df_
    r.line(f"  {nm:15s} DF {df_:9.1f}   running product {tot:11.3e}")
r.kv("log10 of the product", math.log10(tot), ".3f")
r.kv("sum of log10 DF", sum(math.log10(x[1]) for x in chain), ".3f")
r.kv("one path around ALL stages caps the DF at 1/b", 1 / b, ".1f")
# release with a unit activity upstream
for A0 in (1.0e12,):
    r.kv("activity entering the filter chain", A0, ".2e", "Bq")
    r.kv("leaving with the ideal nominal chain", A0 / tot, ".4e", "Bq")
    r.kv("leaving when a 1e-3 bypass surrounds the HEPA stage", A0 * Peff / CH["DF_hepa_nominal"] * 0 + A0 * (Peff) * (1 / CH["DF_cell_prefilter"]) * (1 / CH["DF_iodine_nominal"]), ".4e", "Bq")
r.save(c.out("l_f_df"))
c.publish(df_Peff=Peff, df_DFeff=1 / Peff, df_Pser=Pser, df_Pccf=Pccf, df_tot=tot)

# ------------------------------------------------------------------ f-iodine
r = Report()
tau = IO["bed_depth_cm"] / IO["superficial_velocity_cm_s"]
Pi = math.exp(-IO["k_rate_per_s"] * tau)
r.kv("residence time depth / velocity", tau, ".4f", "s")
r.kv("k tau", IO["k_rate_per_s"] * tau, ".4f")
r.kv("penetration exp(-k tau)", Pi, ".4e")
r.kv("decontamination factor exp(k tau)", 1 / Pi, ".2f")
r.kv("log10 DF", math.log10(1 / Pi), ".4f")
r.line()
for L in (1.0, 2.5, 5.0, 7.5, 10.0):
    t_ = L / IO["superficial_velocity_cm_s"]
    r.line(f"depth {L:5.1f} cm: tau {t_:.3f} s, DF {math.exp(IO['k_rate_per_s'] * t_):10.2f}")
r.line()
for v in (12.5, 25.0, 50.0, 100.0):
    t_ = IO["bed_depth_cm"] / v
    r.line(f"velocity {v:6.1f} cm/s: tau {t_:.3f} s, DF {math.exp(IO['k_rate_per_s'] * t_):10.2f}")
r.line()
for kf, nm in ((1.0, "elemental, k as given"), (0.5, "k halved (humid or aged bed)"), (0.1, "organic form, k / 10"), (0.02, "k / 50")):
    kk = IO["k_rate_per_s"] * kf
    r.line(f"{nm:32s} k {kk:6.2f} 1/s  DF {math.exp(kk * tau):12.2f}")
r.kv("bed volume for 0.3 m2 area and 5 cm depth", IO["bed_area_m2"] * IO["bed_depth_cm"] / 100.0, ".4f", "m3")
r.kv("flow through the bed v A", IO["superficial_velocity_cm_s"] / 100.0 * IO["bed_area_m2"], ".4f", "m3/s")
r.kv("adsorbent mass (density 0.5 g/cm3)", IO["bed_area_m2"] * IO["bed_depth_cm"] / 100.0 * IO["density_g_cm3"] * 1e3, ".2f", "kg")
# a 1e-3 bypass around the bed
Pby = 1e-3 + (1 - 1e-3) * Pi
r.kv("with a 1e-3 bypass: effective penetration", Pby, ".4e")
r.kv("with a 1e-3 bypass: effective DF", 1 / Pby, ".2f")
r.save(c.out("l_f_iodine"))
c.publish(io_tau=tau, io_P=Pi, io_DF=1 / Pi, io_DF_half=math.exp(0.5 * IO["k_rate_per_s"] * tau), io_DF_org=math.exp(0.1 * IO["k_rate_per_s"] * tau),
          io_DF_bypass=1 / Pby)
