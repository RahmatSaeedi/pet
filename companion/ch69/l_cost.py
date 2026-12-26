r"""Lessons c-cbs, c-class, c-scale, c-sum and c-contin: the cost breakdown, the estimate classes, scaling, the
sum of uncertain lines and contingency (A-1360 ... A-1364).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_cost.py"""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
LINES = c.CBS["lines"]
MEDS = [v for _, v in LINES]
SDS = c.UNC["line_log_sd"]
EPCM, OWN = c.CBS["epcm_fraction"], c.CBS["owner_fraction"]
MULT = (1.0 + EPCM) * (1.0 + OWN)           # direct sum -> base estimate

# ------------------------------------------------------------------ c-cbs
r = Report()
r.line("Cost breakdown of the cyclotron facility (A-1360; Mcu; constant money)")
# [start: cbs]
roll = m.rollup(LINES, EPCM, OWN)
esc = m.escalation_factor(c.CBS["spend_profile"], c.CBS["escalation_per_a"])
money_of_day = roll["base"] * esc
# [end: cbs]
r.table(["line", "direct", "epcm", "owner", "base"],
        [[n, v, EPCM * v, OWN * (1 + EPCM) * v, MULT * v] for n, v in LINES]
        + [["total", roll["direct"], roll["indirect"], roll["owner"], roll["base"]]],
        ["", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.kv("direct", roll["direct"], ".3f", "Mcu")
r.kv("Chapter 5 capex of option B", c.C5["capex"]["B"], ".3f", "Mcu")
r.kv("epcm on direct", roll["indirect"], ".3f", "Mcu")
r.kv("owner on direct + epcm", roll["owner"], ".3f", "Mcu")
r.kv("base estimate (constant money)", roll["base"], ".3f", "Mcu")
r.kv("base over direct", roll["base"] / roll["direct"], ".4f")
r.kv("check (1+f_epcm)(1+f_owner)", MULT, ".4f")
r.line()
r.line("Escalation of the three-year spend profile, mid-year convention")
prof = c.CBS["spend_profile"]
rows = []
for t, s in enumerate(prof, 1):
    rows.append([t, s, (1 + c.CBS["escalation_per_a"]) ** (t - 0.5), s * roll["base"],
                 s * roll["base"] * (1 + c.CBS["escalation_per_a"]) ** (t - 0.5)])
r.table(["year", "share", "factor", "constant", "of the day"], rows, ["", ".2f", ".4f", ".3f", ".3f"])
r.kv("escalation factor", esc, ".5f")
r.kv("base in money of the day", money_of_day, ".3f", "Mcu")
r.kv("escalation amount", money_of_day - roll["base"], ".3f", "Mcu")
r.line()
r.line("WBS groups against cost types (Mcu, base)")
rows = []
for g, names in c.CBS["wbs"].items():
    d = sum(v for n, v in LINES if n in names)
    rows.append([g, d, EPCM * d, OWN * (1 + EPCM) * d, MULT * d, MULT * d / roll["base"]])
r.table(["WBS group", "direct", "epcm", "owner", "base", "share"], rows,
        ["", ".3f", ".3f", ".3f", ".3f", ".4f"])
if MAIN:
    r.save(c.out("l_cbs"))
    c.publish(cbs_base=roll["base"], cbs_esc=esc, cbs_mult=MULT)

# ------------------------------------------------------------------ c-class
r = Report()
r.line("Estimate classes as lognormal distributions")
r.line("the five classes are CHAPTER 41's table, read by name: ch41.estimate_class,")
r.line("A-813, tag b from a secondary summary of AACE RP 18R-97 (open item U-403).")
r.line("This chapter adds only the interval the band is read as (A-1361, c).")
conf = c.CLS["confidence"]
z = m.Phiinv(0.5 + conf / 2)
z41 = m.Phiinv(0.5 + c.CONF41 / 2)
r.kv("two-sided confidence of each band, this chapter", conf, ".2f")
r.kv("z for that band", z, ".4f")
r.kv("the same band as Chapter 41 reads it", c.CONF41, ".2f")
r.kv("   z for Chapter 41's interval", z41, ".4f")
r.kv("   every sigma below, read Chapter 41's way, x", z / z41, ".4f")
r.line()
rows, CLASS = [], {}
for i, k in enumerate(c.CLS["class_no"]):
    lo, hi = c.CLS["low"][i], c.CLS["high"][i]
    # [start: band]
    sigma, med = m.lognormal_from_band(lo, hi, conf)
    # [end: band]
    mean = m.ln_mean(med, sigma)
    CLASS[k] = (sigma, med)
    rows.append([k, f"{lo:+.2f}/{hi:+.2f}", sigma, med, mean, m.p_exceed_estimate(med, sigma),
                 m.ln_quantile(med, sigma, 0.80), m.expected_overrun_ratio(med, sigma)])
r.table(["class", "band", "sigma", "median/E", "mean/E", "P(X>E)", "P80/E", "E[over]/E"], rows,
        ["", "", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
r.line()
r.line("The base estimate of the facility (Mcu) against each class")
base = m.rollup(LINES, EPCM, OWN)["base"]
rows = []
for i, k in enumerate(c.CLS["class_no"]):
    lo, hi = c.CLS["low"][i], c.CLS["high"][i]
    sigma, med = CLASS[k]
    rows.append([k, base * (1 + lo), base * (1 + hi), base * med, base * m.ln_quantile(med, sigma, 0.5 + 0.1),
                 base * m.ln_mean(med, sigma)])
r.table(["class", "P10", "P90", "P50", "P60", "mean"], rows, ["", ".3f", ".3f", ".3f", ".3f", ".3f"])
r.line()
s5, med5 = CLASS[5]
s1, med1 = CLASS[1]
r.kv("sigma ratio class 5 over class 1", s5 / s1, ".3f")
r.kv("width ratio P90/P10 class 5", (1 + c.CLS["high"][0]) / (1 + c.CLS["low"][0]), ".4f")
r.kv("width ratio P90/P10 class 1", (1 + c.CLS["high"][4]) / (1 + c.CLS["low"][4]), ".4f")
r.line()
r.line("What a class step BUYS: definition maturity against accuracy")
# [start: step]
mids = [0.5 * (lo + hi) for lo, hi in c.CLS["definition_pct"]]
sgs = [CLASS[k][0] for k in c.CLS["class_no"]]
fit = m.ols_loglog(mids, sgs)
n_fit, a_fit, se_n = fit["n"], fit["a"], fit["se_n"]
# [end: step]
rows = []
for i, k in enumerate(c.CLS["class_no"]):
    lo, hi = c.CLS["definition_pct"][i]
    if i == 0:
        rows.append([k, f"{lo}-{hi}", mids[i], sgs[i], "", "", ""])
    else:
        rows.append([k, f"{lo}-{hi}", mids[i], sgs[i], mids[i] / mids[i - 1],
                     sgs[i - 1] / sgs[i],
                     math.log(sgs[i] / sgs[i - 1]) / math.log(mids[i] / mids[i - 1])])
r.table(["class", "defin. %", "mid %", "sigma", "mid x", "sigma /", "d ln s/d ln mid"],
        rows, ["", "", ".1f", ".4f", ".3f", ".4f", ".3f"])
r.line()
r.kv("power-law fit of sigma on definition midpoint: exponent", n_fit, ".4f")
r.kv("   its standard error", se_n, ".4f")
r.kv("   prefactor exp(a)", math.exp(a_fit), ".4f")
r.line("so halving the accuracy band costs 2^(1/|exponent|) x the definition:")
r.kv("   definition multiple that halves sigma", 2 ** (1 / abs(n_fit)), ".2f")
r.line()
i3, i2 = c.CLS["class_no"].index(3), c.CLS["class_no"].index(2)
s3, md3 = CLASS[3]
s2, md2 = CLASS[2]
p80_3, p80_2 = m.ln_quantile(md3, s3, 0.80), m.ln_quantile(md2, s2, 0.80)
r.line("The step the campus faces now: class 3 -> class 2")
r.kv("definition maturity, class 3", f"{c.CLS['definition_pct'][i3]} %")
r.kv("definition maturity, class 2", f"{c.CLS['definition_pct'][i2]} %")
r.kv("sigma falls from .. to", f"{s3:.4f} .. {s2:.4f}")
r.kv("   narrower by (on the class-3 sigma)", 100 * (1 - s2 / s3), ".1f", "%")
r.kv("P80 contingency, class 3", base * (p80_3 - 1), ".4f", "Mcu")
r.kv("P80 contingency, class 2", base * (p80_2 - 1), ".4f", "Mcu")
r.kv("   the step releases", base * (p80_3 - p80_2), ".4f", "Mcu")
r.kv("   as % of the base estimate", 100 * (p80_3 - p80_2), ".2f")
r.line()
r.line("Class 5's band is the only LOG-SYMMETRIC one: 0.50 x 2.00 = 1 exactly")
for i, k in enumerate(c.CLS["class_no"]):
    r.kv(f"  ln[(1+l)(1+h)] class {k}",
         math.log((1 + c.CLS["low"][i]) * (1 + c.CLS["high"][i])), "+.6f")
r.line()
r.line("The P(X>E) column: the chance that a budget set at E is exceeded.")
r.line("Chapter 68's sigma 0.35 (decommissioning 40 a ahead), for comparison:")
b35 = (math.exp(-z * 0.35), math.exp(z * 0.35))
r.kv("  sigma 0.35 band P10/P90 over median", f"{b35[0]:.3f} / {b35[1]:.3f}")
r.kv("  the same band as class-5 low/high", f"{b35[0] - 1:+.3f} / {b35[1] - 1:+.3f}")
if MAIN:
    r.save(c.out("l_class"))
    c.publish(sigma_class5=s5, sigma_class1=s1, med_class5=med5, pexc_class5=m.p_exceed_estimate(med5, s5))

# ------------------------------------------------------------------ c-scale
r = Report()
r.line("Scaling a cost with a power law (A-1362)")
S0 = np.array(c.SCL["vendor_sizes_GBq_per_batch"], float)
rng = np.random.default_rng(int(c.SCL["seed"]))
noise = rng.standard_normal(len(S0))
C0 = c.SCL["truth_C0_Mcu"] * (S0 / c.SCL["truth_S0"]) ** c.SCL["truth_exponent"] * np.exp(c.SCL["noise_log_sd"] * noise)
# [start: fit]
fit = m.ols_loglog(S0, C0)
# [end: fit]
r.table(["size GBq/batch", "quote Mcu", "ln size", "ln quote"],
        [[s, q, math.log(s), math.log(q)] for s, q in zip(S0, C0)], ["", ".3f", ".4f", ".4f"])
r.line()
r.kv("fitted exponent n", fit["n"], ".4f")
r.kv("standard error of n", fit["se_n"], ".4f")
r.kv("true exponent of the generator", c.SCL["truth_exponent"], ".4f")
r.kv("(fit - truth)/se", (fit["n"] - c.SCL["truth_exponent"]) / fit["se_n"], ".3f")
r.kv("residual sd of ln C", fit["s"], ".4f")
r.kv("generator noise sd", c.SCL["noise_log_sd"], ".4f")
r.kv("quotes", fit["N"])
r.line()
r.line("Doubling the 400 GBq/batch module to 800 and extrapolating to 3200 (x8)")
S_ref = 400.0
C_ref = float(np.exp(fit["a"] + fit["n"] * math.log(S_ref)))
rows = []
for nm, n in (("rule 0.6", c.SCL["rule_exponent"]), ("fit", fit["n"]), ("fit - 2 se", fit["n"] - 2 * fit["se_n"]),
              ("fit + 2 se", fit["n"] + 2 * fit["se_n"]), ("range low 0.5", c.SCL["exponent_range"][0]),
              ("range high 0.8", c.SCL["exponent_range"][1])):
    rows.append([nm, n, 2 ** n, m.scale_cost(C_ref, S_ref, 2 * S_ref, n), 8 ** n, m.scale_cost(C_ref, S_ref, 8 * S_ref, n)])
r.table(["exponent", "n", "x2 factor", "C(800)", "x8 factor", "C(3200)"], rows,
        ["", ".4f", ".4f", ".3f", ".4f", ".3f"])
r.line()
r.kv("fitted cost at 400 GBq/batch", C_ref, ".4f", "Mcu")
r.kv("se of ln C at 400 (mean line)", m.predict_se(fit, 400.0), ".4f")
r.kv("se of ln C at 3200 (mean line)", m.predict_se(fit, 3200.0), ".4f")
r.kv("se of ln C at 100", m.predict_se(fit, 100.0), ".4f")
r.kv("ratio of the two (extrapolation)", m.predict_se(fit, 3200.0) / m.predict_se(fit, 400.0), ".3f")
r.kv("exponent-only share of the 3200 se", fit["se_n"] * math.log(3200.0 / math.exp(fit["xbar"])) / m.predict_se(fit, 3200.0), ".3f")
r.line()
r.line("Why 0 < n < 1: a vessel costs like its surface, capacity like volume")
r.kv("surface over volume exponent", 2.0 / 3.0, ".4f")
r.kv("fixed fraction 0.25 of cost at S0 (n=0), rest as surface", 0.25 * 1 + 0.75 * 2 ** (2 / 3), ".4f", "x2 factor")
r.kv("effective exponent of that mix", math.log(0.25 + 0.75 * 2 ** (2 / 3)) / math.log(2), ".4f")
if MAIN:
    r.save(c.out("l_scale"))
    c.publish(scale_n=fit["n"], scale_se_n=fit["se_n"], scale_C_ref=C_ref)

# ------------------------------------------------------------------ c-sum
r = Report()
r.line("Six uncertain lines: independence is the optimistic assumption (A-1363)")
n_mc = int(c.UNC["mc_n"])
nb = int(c.UNC["batches"])
p = c.UNC["target_p"]
z80 = m.Phiinv(p)
rows, SUM = [], {}
rng = np.random.default_rng(int(c.UNC["seed"]))
sum_p80 = sum(v * math.exp(s * z80) for v, s in zip(MEDS, SDS))
sum_med = sum(MEDS)
sum_mean = sum(m.ln_mean(v, s) for v, s in zip(MEDS, SDS))
for rho in c.UNC["rho_grid"]:
    # [start: sumline]
    X = m.sample_lines(rng, MEDS, SDS, rho, n_mc)
    T = X.sum(axis=1)
    # [end: sumline]
    mean, se_mean = m.mean_se(T)
    q50, se50 = m.quantile_batches(T, 0.5, nb)
    q80, se80 = m.quantile_batches(T, p, nb)
    SUM[rho] = (mean, T.std(ddof=1), q50, q80, se80)
    rows.append([rho, mean, se_mean, T.std(ddof=1), q50, q80, se80, sum_p80, (sum_p80 - q80) / sum_p80])
r.line(f"histories n = {n_mc}; quantile standard errors from {nb} batches")
r.table(["rho", "mean", "se mean", "sd", "P50", "P80", "se P80", "sum of P80", "overstate"], rows,
        ["", ".3f", ".4f", ".3f", ".3f", ".3f", ".4f", ".3f", ".4f"])
r.line()
r.kv("sum of the line medians", sum_med, ".3f", "Mcu")
r.kv("sum of the line means", sum_mean, ".3f", "Mcu")
r.kv("sum of the line P80", sum_p80, ".3f", "Mcu")
q80_1, se80_1 = SUM[1.0][3], SUM[1.0][4]
r.kv("rho = 1: P80 of the sum - sum of P80", q80_1 - sum_p80, ".4f", "Mcu")
r.kv("   its standard error", se80_1, ".4f", "Mcu")
r.kv("   in standard errors", (q80_1 - sum_p80) / se80_1, ".2f")
r.line()
r.line("Sd of the sum at each rho: closed form against the sample")
# [start: sdsum]
def sd_closed(rho):
    tot = 0.0
    for i, (vi, si) in enumerate(zip(MEDS, SDS)):
        for j, (vj, sj) in enumerate(zip(MEDS, SDS)):
            if i == j:
                tot += (math.exp(si * si) - 1.0) * math.exp(si * si) * vi * vi
            else:
                tot += vi * vj * math.exp(0.5 * (si * si + sj * sj)) * (math.exp(rho * si * sj) - 1.0)
    return math.sqrt(tot)
# [end: sdsum]
rows = [[rho, sd_closed(rho), SUM[rho][1], SUM[rho][1] - sd_closed(rho)] for rho in c.UNC["rho_grid"]]
r.table(["rho", "closed form", "sample", "difference"], rows, [".1f", ".4f", ".4f", ".4f"])
sd_lines = [math.sqrt((math.exp(s_ * s_) - 1.0) * math.exp(s_ * s_)) * v for v, s_ in zip(MEDS, SDS)]
r.kv("sum of the line sds (a bound on the sd of the sum)", sum(sd_lines), ".4f", "Mcu")
r.line()
r.line("Two lines by hand: medians 3.6 and 4.8, log-sd 0.15 and 0.25")
a, b = (3.6, 0.15), (4.8, 0.25)
r.kv("P80 of line 1", a[0] * math.exp(a[1] * z80), ".4f")
r.kv("P80 of line 2", b[0] * math.exp(b[1] * z80), ".4f")
r.kv("sum of the two P80", a[0] * math.exp(a[1] * z80) + b[0] * math.exp(b[1] * z80), ".4f")
if MAIN:
    r.save(c.out("l_sum"))
    c.publish(sum_p80_lines=sum_p80, sum_rho0_p80=SUM[0.0][3], sum_rho03_p80=SUM[0.3][3], sum_rho1_p80=SUM[1.0][3],
              sum_rho1_se=se80_1)

# ------------------------------------------------------------------ c-contin
r = Report()
r.line("Contingency: from a percentage rule to a confidence level (A-1363, A-1364)")
base = roll["base"]
reg = c.RSK["register"]
rng = np.random.default_rng(int(c.UNC["seed"]) + 1)
# [start: contin]
X = m.sample_lines(rng, MEDS, SDS, c.UNC["rho_base"], n_mc).sum(axis=1) * MULT
R = m.sample_risks(rng, reg, n_mc)
TOT = X + R
# [end: contin]
parts = {"estimate only": X, "risks only": R + base, "both": TOT}
rows = []
for name, v in parts.items():
    q50, s50 = m.quantile_batches(v, 0.5, nb)
    q80, s80 = m.quantile_batches(v, 0.8, nb)
    q90, s90 = m.quantile_batches(v, 0.9, nb)
    rows.append([name, v.mean(), q50, q80, s80, q90, s90])
r.line(f"base estimate {base:.3f} Mcu; histories n = {n_mc}; batches {nb}")
r.table(["part", "mean", "P50", "P80", "se P80", "P90", "se P90"], rows, ["", ".3f", ".3f", ".3f", ".4f", ".3f", ".4f"])
r.line()
ev_risk = m.risk_expected(reg)
r.kv("expected value of the register", ev_risk, ".4f", "Mcu")
r.kv("sample mean of the register", float(R.mean()), ".4f", "Mcu")
r.kv("   standard error", float(R.std(ddof=1) / math.sqrt(n_mc)), ".4f", "Mcu")
r.kv("share of histories with no risk occurring", float((R == 0).mean()), ".4f")
r.kv("the largest single expected value", max(p_ * med * math.exp(0.5 * sd * sd) for _, p_, med, sd in reg), ".4f", "Mcu")
r.line()
q80, s80 = m.quantile_batches(TOT, 0.8, nb)
q50, s50 = m.quantile_batches(TOT, 0.5, nb)
flat = c.RSK["flat_rule"] * base
r.kv("flat rule: 10 % of the base", flat, ".4f", "Mcu")
r.kv("probability that base + flat suffices", float((TOT <= base + flat).mean()), ".4f")
r.kv("   standard error of that share", math.sqrt(0.25 / n_mc), ".4f")
r.kv("P50 contingency", q50 - base, ".4f", "Mcu")
r.kv("P80 contingency", q80 - base, ".4f", "Mcu")
r.kv("P80 contingency as % of base", 100 * (q80 - base) / base, ".2f")
r.kv("P80 contingency over the flat rule", (q80 - base) / flat, ".3f")
r.kv("mean contingency (mean total - base)", float(TOT.mean()) - base, ".4f", "Mcu")
r.line()
r.line("Contingency by confidence level")
rows = []
for pp in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
    q, s = m.quantile_batches(TOT, pp, nb)
    rows.append([pp, q - base, s, 100 * (q - base) / base])
r.table(["P", "contingency", "se", "% of base"], rows, ["", ".3f", ".4f", ".2f"])
r.line()
r.line("The register risk by risk: expected value and chance of occurring")
rows = []
for nm, p_, med, sd in reg:
    rows.append([nm, p_, med, sd, p_ * med * math.exp(0.5 * sd * sd)])
r.table(["risk", "p", "median", "log-sd", "p x mean"], rows, ["", ".2f", ".2f", ".2f", ".4f"])
if MAIN:
    r.save(c.out("l_contin"))
    c.publish(contin_p80=q80 - base, contin_p80_se=s80, contin_p50=q50 - base, contin_flat=flat,
              contin_flat_conf=float((TOT <= base + flat).mean()), contin_ev_risk=ev_risk,
              contin_mean=float(TOT.mean()) - base)
