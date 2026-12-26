"""Lesson d: nitrogen-16 in the primary water. O-16(n,p)N-16 above 10.24 MeV,
per-atom rate from the ANL fast flux and the fission spectrum, activity
leaving the core, decay through a delay, and the photon source."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
Es, sg = c.o16np()
E, chi = c.pfns()
thr = float(Es[0])
# [start: rate]
sig_chi = m.spectrum_average(Es, sg, E, chi, E_lo=5.531e-3)  # barn
phi_g1 = float(data.reg("hrr_anl.flux_leu_bol")[0])  # n/cm2/s, E>5.5 keV
R = phi_g1 * sig_chi * 1e-24                         # 1/s per O-16 atom
# [end: rate]
r.kv("threshold (first ENDF point)", thr, ".4f", "MeV")
r.kv("sigma_np at 14 MeV (ENDF/B-VIII.0)", float(sg[list(Es).index(min(Es, key=lambda e: abs(e - 14.0)))]) * 1e3, ".2f", "mb")
r.kv("fission-spectrum average, E>5.531 keV", sig_chi * 1e3, ".4f", "mb")
r.kv("fission-spectrum average, all E", m.spectrum_average(Es, sg, E, chi) * 1e3, ".4f", "mb")
r.kv("ANL core-average flux, E>5.531 keV", phi_g1, ".4e", "n/(cm2 s)")
r.kv("rate per O-16 atom R", R, ".4e", "1/s")
rho = float(data.reg("hyd20.anl_th_10mw")["rho"]) * 1e-3           # g/cm3
nO = rho * m.N_A / 18.01528
r.kv("water density, ANL property T (48 C)", rho, ".5f", "g/cm3")
r.kv("O atoms per cm3", nO, ".4e")
r.kv("N-16 production per cm3 of water", nO * R, ".4e", "1/(cm3 s)")
T = c.nuc()["N-16"]["half_life_s"]
lam = c.lam("N-16")
h = float(data.reg("hrr.active_height")) / 10.0                     # cm
v = float(data.reg("hyd20.anl_th_10mw")["v_ms"]) * 100.0
tc = h / v
r.kv("half-life N-16 (ENDF/B-VIII.0)", T, ".2f", "s")
r.kv("decay constant", lam, ".5f", "1/s")
r.kv("core transit time = height / v", tc, ".4f", "s")
r.kv("lam t_core", lam * tc, ".5f")
Ccm3 = m.n16_activity_conc(nO, R, lam, tc)
r.kv("activity per cm3 leaving the core", Ccm3, ".4e", "Bq/cm3")
n_ch = int(data.reg("hyd20.flow_channels_per_plate"))
a_ch = float(data.reg("hyd20.anl_th_10mw")["channel_mm"]) / 10 * float(data.reg("hyd20.anl_th_10mw")["channel_width_cm"])
Q = n_ch * a_ch * v
r.kv("flow through the channels", Q, ".4e", "cm3/s")
r.kv("  as m3/h (benchmark total 1000)", Q * 3600 / 1e6, ".1f")
Aflow = Ccm3 * Q
r.kv("activity in the water passing in 1 s", Aflow, ".4e", "Bq")
ph = m.photons_per_Bq(c.lines("N-16"))
r.kv("photons per decay (all lines)", ph, ".4f")
r.kv("6.129 MeV line per decay", dict((round(a, 1), b) for a, b in c.lines("N-16"))[6128.6], ".3f")
r.kv("photons per s from that water", Aflow * ph, ".4e", "1/s")
r.line()
dl = c.reg("n16_holdup")["holdup_s"]
rows = []
for t in dl:
    f = math.exp(-lam * t)
    rows.append([t, f, Ccm3 * f, Aflow * f, Aflow * f * c.gamma_K("N-16") / 1e6])
r.line("water passing in one second (%.0f L) carries the activity below" % (Q / 1e3))
r.table(["delay s", "exp(-lam t)", "Bq/cm3", "Bq in 1 s", "uGy/h at 1 m"],
        rows, [".0f", ".4e", ".3e", ".3e", ".3e"])
r.line("kerma = activity (MBq) x Gamma_K, unshielded point source, 1 m")
r.line()
# independent route to the same average: the Watt fit of Chapter 6 in place of
# the tabulated PFNS (different spectrum representation, same cross section)
w = data.nuclear()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
import numpy as np
a_w = c.printed("companion/ch06/expected/we9_pfns.txt", "Watt fit a")
b_w = c.printed("companion/ch06/expected/we9_pfns.txt", "Watt fit b")
Ew = np.linspace(1e-4, 30.0, 300000)
cw = np.exp(-Ew / a_w) * np.sinh(np.sqrt(b_w * Ew))
cw = cw / m._trapz(cw, Ew)
sg_w = m.spectrum_average(Es, sg, Ew, cw, E_lo=5.531e-3)
r.kv("Watt fit: fraction above 10.2445 MeV", m.fraction_above(Ew, cw, thr), ".4e")
r.kv("PFNS table: fraction above 10.2445 MeV", m.fraction_above(E, chi, thr), ".4e")
r.kv("Watt fit: spectrum average", sg_w * 1e3, ".4f", "mb")
r.kv("Watt / table", sg_w / sig_chi, ".3f")
r.line()
# a second route with OTHER physics: neutrons above the threshold are born with
# the fission spectrum and leave that energy range at their first real collision
# (removal), so flux = births / Sigma_R; no slowed-down flux enters.
src = "companion/ch23/expected/l_core_source.txt"
q = c.printed("companion/ch32/expected/l_c_core.txt", "neutron source density, average")
sr = {s: float(v) for s, v in c.load(33, "model").SIGMA_R_RHO.items()}
rw = c.load(33, "model").sigma_removal(c.load(33, "slow_constants").WATER, 1.0)
SR = c.printed(src, "partial density water") * rw + c.printed(src, "partial density Al") * sr["Al"]
hi = m.fraction_above(E, chi, thr)
phi_a = phi_g1 * hi / m.fraction_above(E, chi, 5.531e-3)
phi_b = q * hi / SR
r.kv("flux above the threshold, shape route", phi_a, ".3e", "n/(cm2 s)")
r.kv("removal cross section of the core, no U", SR, ".4f", "1/cm")
r.kv("flux above the threshold, removal route", phi_b, ".3e", "n/(cm2 s)")
r.kv("removal route / shape route", phi_b / phi_a, ".3f")
r.save(c.out("l_d_n16"))
