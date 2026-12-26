"""Lessons i-intest and i-std: in-place testing statistics and what a rating means."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

T, CH, F = c.R("intest"), c.R("chain"), c.R("filter")

# ------------------------------------------------------------------ i-intest
r = Report()
flow_cm3_s = T["flow_L_min"] * 1000.0 / 60.0
t = T["count_time_s"]
Cup = T["upstream_per_cm3"]
bg = T["background_per_s"]
Nup = Cup * flow_cm3_s * t
r.kv("sample flow", flow_cm3_s, ".3f", "cm3/s")
r.kv("sample volume in one count", flow_cm3_s * t, ".1f", "cm3")
r.kv("upstream counts in one count time", Nup, ".4e")
r.kv("background counts in one count time", bg * t, ".2f")
r.line()
Pn = 1.0 / CH["DF_hepa_nominal"]
b = CH["bypass_fraction"]
Peff = b + (1 - b) * Pn
for nm, P in (("rating comparator, P = 1 - 0.995", 1 - T["efficiency_ref"]),
              ("nominal stage 1/DF", Pn), ("stage with bypass", Peff)):
    N = P * Nup
    r.line(f"{nm}:")
    r.line(f"  P {P:.4e}, counts {N:.4e}, relative sd {1 / math.sqrt(N):.2e}")
r.line()
r.line("detection limit (Currie): background B counts, L_D = 2.71 + 4.65 sqrt(B)")
B = bg * t
Lc = 2.33 * math.sqrt(B)
LD = 2.71 + 4.65 * math.sqrt(B)
r.kv("critical level 2.33 sqrt(B)", Lc, ".3f")
r.kv("detection limit L_D", LD, ".3f")
r.kv("smallest measurable penetration L_D / N_up", LD / Nup, ".3e")
r.kv("largest measurable DF", Nup / LD, ".3e")
r.line()
r.line("time for 10 % statistics on the net rate, background counted as long:")
for P in (1e-4, 1e-6, 1e-8, 1e-9):
    s = P * Cup * flow_cm3_s
    tt = 100.0 * (s + 2 * bg) / s ** 2
    r.line(f"  P {P:7.0e}: net {s:10.4e}/s, time {tt:10.1f} s = {tt / 60.0:8.2f} min")
r.line()
r.line("localised leak, area fraction phi, local penetration 1:")
for phi in (1e-5, 1e-4, 1e-3, 1e-2):
    Pt = phi + (1 - phi) * Pn
    r.line(f"  phi {phi:7.0e}: P {Pt:.4e}, DF {1 / Pt:9.1f}, P/Pn {Pt / Pn:8.3f}")
r.kv("bypass equal to the nominal penetration: phi", Pn, ".1e")
r.line()
r.kv("statistical sd at P = 1e-3 (one count)", 1 / math.sqrt(1e-3 * Nup), ".2e")
r.save(c.out("l_i_intest"))
c.publish(it_Nup=Nup, it_LD=LD, it_Pmin=LD / Nup)

# ------------------------------------------------------------------ i-std
r = Report()
r.line("efficiency E = 1 - P and decontamination factor 1/P:")
for E in (0.9, 0.99, 0.995, 0.999, 0.9995, 0.99995, 0.999999):
    r.line(f"  E {E:10.6f}: P {1 - E:10.3e}, DF {1 / (1 - E):12.1f}")
r.line()
F2 = dict(F, face_velocity_cm_s=2 * F["face_velocity_cm_s"])
dmp = c.V()["fib_mpps"]
r.line("the same model filter read at four test sizes (um): P and DF")
for d in (dmp, 0.3, 0.5):
    P = m.filter_P(d, F)
    r.line(f"  d {d:6.4f}: P {P:.3e}, DF {1 / P:.3e}, E {1 - P:.9f}")
Pm, P03, Pv = m.filter_P(dmp, F), m.filter_P(0.3, F), m.filter_P(dmp, F2)
r.kv("ratio DF(0.3 um) / DF(worst size)", (1 / P03) / (1 / Pm), ".2f")
r.kv("worst-size P at double velocity", Pv, ".3e")
r.kv("ratio of worst-size P, double over base velocity", Pv / Pm, ".3f")
r.kv("DF stage with bypass b = 1e-3 (the rating of the pair)", 1 / Peff, ".1f")
r.kv("the same stage tested at the worst size", (1 / (b + (1 - b) * Pm)), ".1f")
r.line()
r.line("questions a rating must answer (counted, not valued):")
for i, q in enumerate(("which particle size", "which face velocity", "which aerosol (solid, liquid)",
                       "efficiency or penetration, and to how many digits", "frame leakage included or not"), 1):
    r.line(f"  {i}. {q}")
r.save(c.out("l_i_std"))
c.publish(std_ratio_03_worst=(1 / P03) / (1 / Pm), std_Pv_ratio=Pv / Pm)
