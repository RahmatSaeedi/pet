"""Trace file: the hand-computed numbers of lessons e-n16, e-hot, f-df, f-iodine that no other
program printed. Each block is read by the lesson that quotes the number."""
import math

import common as c
from homayoun.report import Report
from homayoun.data import reg

LN2 = math.log(2.0)
NP, HC, CH, IO = c.R("n16_pipe"), c.R("hotcell"), c.R("chain"), c.R("iodine")
HL = c.R("ar41_hall")

# ---- e-n16: survival after 10, 30, 60 s
from homayoun import data
T_n = float(data.nuclear()["photon32"]["nuclides"]["N-16"]["half_life_s"])
lam = LN2 / T_n
r = Report()
r.kv("half-life N-16 (data)", T_n, ".3f", "s")
r.kv("lambda = ln2 / T", lam, ".6f", "1/s")
for t in (10.0, 30.0, 60.0):
    r.line(f"  t = {t:4.0f} s: lambda t {lam * t:8.4f}  survival {math.exp(-lam * t):.6f}  factor {math.exp(lam * t):10.2f}")
r.save(c.out("l_trace_n16"))

# ---- e-hot: F-18 and C-11 leave fraction at 10 and 60 changes per hour; dilution in the stack
r = Report()
for ach in (10.0, 60.0):
    n = ach / 3600.0
    for nm in ("F-18", "C-11"):
        lm = LN2 / c.half_life_s(nm)
        r.line(f"  {ach:3.0f}/h {nm}: n {n:.6f} lambda {lm:.4e}")
        r.line(f"      leaves n/(n+lambda) {n / (n + lm):.4f}, decays in cell {1 - n / (n + lm):.4f}")
Qc = HC["V_cell_m3"] * HC["ach_per_h"] / 3600.0
Qh = HL["V_hall_m3"] * HL["ach_per_h"] / 3600.0
W32 = reg("ch32.hotcell_week")
A_week = W32["fdg_batch_GBq_EOB"] * 1e9 * math.exp(-LN2 * W32["fdg_eob_to_cell_min"] * 60 / c.half_life_s("F-18"))
Cc = A_week * HC["airborne_fraction"] / HC["V_cell_m3"]
r.kv("cell extract flow V n", Qc, ".4f", "m3/s")
r.kv("hall extract flow V n", Qh, ".4f", "m3/s")
r.kv("dilution factor (Qc + Qh) / Qc", (Qc + Qh) / Qc, ".2f")
r.kv("cell concentration just after the puff", Cc, ".3e", "Bq/m3")
r.kv("mixed concentration", Cc / ((Qc + Qh) / Qc), ".3e", "Bq/m3")
r.save(c.out("l_trace_hot"))

# ---- f-df: bypass and beta sensitivity of a stage with P = 1e-3
r = Report()
P = 1.0 / CH["DF_hepa_nominal"]
for b in (1e-4, 1e-3, 1e-2):
    Pe = b + (1 - b) * P
    r.line(f"  b {b:7.0e}: P_eff {Pe:.5e}  DF_eff {1 / Pe:9.2f}")
P1 = CH["bypass_fraction"] + (1 - CH["bypass_fraction"]) * P
for beta in (0.01, 0.1):
    Pm = (1 - beta) * P1 * P1 + beta * P1
    r.line(f"  beta {beta:5.2f}: <P> {Pm:.4e} <DF> {1 / Pm:9.1f} share {(1 / Pm) / (1 / P1 ** 2):.4f}")
r.kv("independent pair DF 1/P_eff^2", 1 / P1 ** 2, ".4e")
r.save(c.out("l_trace_df"))

# ---- f-iodine: two 5 cm beds against one 10 cm bed, bypass 1e-3 per frame
r = Report()
tau = IO["bed_depth_cm"] / IO["superficial_velocity_cm_s"]
Pi = math.exp(-IO["k_rate_per_s"] * tau)
b = 1e-3
Pb = b + (1 - b) * Pi
r.kv("one 5 cm bed, no bypass: penetration", Pi, ".4e")
r.kv("one 5 cm bed with bypass: P_eff", Pb, ".4e")
r.kv("two such beds in series: P", Pb ** 2, ".4e")
r.kv("two such beds in series: DF", 1 / Pb ** 2, ".4e")
r.kv("ideal two beds, no bypass: DF", 1 / Pi ** 2, ".4e")
Pd = Pi ** 2
Pdb = b + (1 - b) * Pd
r.kv("one 10 cm bed, no bypass: penetration", Pd, ".4e")
r.kv("one 10 cm bed with one frame bypass: P_eff", Pdb, ".4e")
r.kv("one 10 cm bed with one frame bypass: DF", 1 / Pdb, ".2f")
r.save(c.out("l_trace_iodine"))
