"""Lesson h-hold: hold-up by decay for several nuclides; batch-tank volume; Currie's
detection limit; Monte Carlo check of the two error rates."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

H = c.R("holdup")
V = c.V()
r = Report()
A0 = H["event_activity_MBq"] * 1e6
Vev = H["event_volume_m3"]
C0 = A0 / Vev
Cr = H["reference_Bq_per_m3"]
r.kv("spilled activity", H["event_activity_MBq"], ".0f", "MBq")
r.kv("event volume", Vev, ".1f", "m3")
r.kv("initial concentration", C0, ".3e", "Bq/m3")
r.kv("teaching reference concentration (NOT a limit)", Cr, ".1e", "Bq/m3")
r.kv("ratio C0 / Cr", C0 / Cr, ".1f")
r.kv("halves needed log2(C0/Cr)", math.log2(C0 / Cr), ".4f")
r.line()
r.line("nuclide   T1/2       hold time for C0 -> Cr    (same ratio for each)")
hold = {}
for nm in ("F-18", "Ga-68", "Cu-64", "Zr-89", "Co-60"):
    th = c.half_life_s(nm)
    ht = m.holdup_time_h(th / 3600.0, C0, Cr)
    hold[nm] = ht
    if ht < 48:
        s = f"{ht:10.3f} h"
    elif ht < 24 * 400:
        s = f"{ht / 24:10.2f} d"
    else:
        s = f"{ht / 8766:10.1f} yr"
    r.line(f"  {nm:<6}  {th / 3600:11.3f} h   {s}")
r.line()
Qf = H["tank_flow_m3_per_h"]
Th = hold["F-18"]
r.kv("tank flow", Qf, ".1f", "m3/h")
r.kv("F-18 hold time", Th, ".4f", "h")
r.kv("batch tank volume = flow x hold time", Qf * Th, ".3f", "m3")
r.kv("two alternating tanks, each", Qf * Th, ".3f", "m3")
r.kv("volume to hold the event itself", Vev, ".1f", "m3")
r.line()
# Currie
B = H["count_background"]
Lc, Ld = m.currie(B, H["k_alpha"], H["k_beta"])
r.kv("background counts B (each of sample and blank)", B, ".0f")
r.kv("sigma0 = sqrt(2B)", math.sqrt(2 * B), ".4f")
r.kv("critical level L_C = 1.645 sqrt(2B)", Lc, ".4f", "counts")
r.kv("detection limit L_D", Ld, ".4f", "counts")
r.kv("check 2.706 + 4.653 sqrt(B)", 1.645 ** 2 + 2 * 1.645 * math.sqrt(2 * B), ".4f")
lam = math.log(2) / c.half_life_s("F-18")
tc_ = H["count_time_s"]
dec = (1 - math.exp(-lam * tc_)) / (lam * tc_)
eff = H["efficiency"]
Amin = Ld / (eff * tc_ * dec)
Cmin = Amin / (H["sample_L"] / 1000.0)
r.kv("decay during the %.0f s count" % tc_, dec, ".5f")
r.kv("minimum detectable activity in the sample", Amin, ".4f", "Bq")
r.kv("as concentration", Cmin, ".2f", "Bq/m3")
r.kv("reference / detection concentration", Cr / Cmin, ".3f")
# Monte Carlo
N = H["mc_n"]
p0, s0 = m.currie_mc(B, 0.0, N, H["seed"], Lc)
p1, s1 = m.currie_mc(B, Ld, N, H["seed"] + 1, Lc)
r.line()
r.line(f"Monte Carlo, N = {N} trials of (gross, blank) Poisson counts")
r.kv("P(net > L_C) with no activity (target 0.05)", p0, ".4f")
r.kv("standard error", s0, ".4f")
r.kv("P(net > L_C) at signal L_D (target 0.95)", p1, ".4f")
r.kv("standard error", s1, ".4f")
r.save(c.out("l_h_hold"))
c.publish(C0=C0, ratio_C0_Cr=C0 / Cr, halves=math.log2(C0 / Cr), hold_F18_h=hold["F-18"], hold_Ga68_h=hold["Ga-68"], hold_Cu64_h=hold["Cu-64"],
          hold_Zr89_h=hold["Zr-89"], hold_Co60_h=hold["Co-60"], tank_vol=Qf * Th, Lc=Lc, Ld=Ld, Cmin=Cmin, Amin=Amin, dec_count=dec,
          mc_false=p0, mc_false_se=s0, mc_det=p1, mc_det_se=s1, ref_over_cmin=Cr / Cmin)
