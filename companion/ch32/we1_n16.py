"""WE 32-1: N-16 through the primary circuit -- how long must water be held
for the 6.13 MeV photon source to fall by a given factor, and what volume of
water passes in that time (a time, not a design)."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
lam = c.lam("N-16")
T = c.nuc()["N-16"]["half_life_s"]
Es, sg = c.o16np()
E, chi = c.pfns()
sig = m.spectrum_average(Es, sg, E, chi, E_lo=5.531e-3)
phi = float(data.reg("hrr_anl.flux_leu_bol")[0])
R = phi * sig * 1e-24
rho = float(data.reg("hyd20.anl_th_10mw")["rho"]) * 1e-3
nO = rho * m.N_A / 18.01528
v = float(data.reg("hyd20.anl_th_10mw")["v_ms"]) * 100.0
tc = float(data.reg("hrr.active_height")) / 10.0 / v
C0 = m.n16_activity_conc(nO, R, lam, tc)
chan = data.reg("hyd20.anl_th_10mw")
Q = int(data.reg("hyd20.flow_channels_per_plate")) * float(chan["channel_mm"]) / 10 * float(chan["channel_width_cm"]) * v
pipe = float(c.reg("n16_holdup")["pipe_run_s"])
r.kv("concentration leaving the core", C0, ".4e", "Bq/cm3")
# [start: solve]
t_hold = math.log(1000) / lam                    # s, from t = ln(A0/A)/lam
V_pass = Q * t_hold / 1e6                   # m3 of water passing meanwhile
# [end: solve]
r.kv("hold time for a factor 1e-3 (ln 1000 / lam)", t_hold, ".2f", "s")
r.kv("  in half-lives", math.log(1000) / lam / T, ".2f")
r.kv("hold time for a factor 1e-6", math.log(1e6) / lam, ".2f", "s")
r.kv("volume passing in 1e-3 hold time", V_pass, ".2f", "m3")
r.kv("after the 3 s pipe run only", math.exp(-lam * pipe), ".4f")
r.line()
r.line("remaining after core + pipe run + hold (factor and Bq/cm3)")
rows = []
for h in c.reg("n16_holdup")["holdup_s"]:
    f = math.exp(-lam * (pipe + h))
    rows.append([h, f, C0 * f])
r.table(["hold s", "factor", "Bq/cm3"], rows, [".0f", ".4e", ".3e"])
r.line("saturation check: lam t_core = %.4f (production is far from balance)" % (lam * tc))
r.kv("concentration if the core were infinitely long", nO * R, ".4e", "Bq/cm3")
r.kv("leaving-core / saturation", C0 / (nO * R), ".4f")
r.save(c.out("we1_n16"))
