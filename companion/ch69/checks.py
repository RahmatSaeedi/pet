r"""Chapter 69 checks: every verification quoted in the lessons, each with what DIFFERS between the two
routes and ONE of the four independence labels.  Writes expected/checks.txt and expected/checks.json
(unrounded).  Raw strings only.

The four labels: independent; consistency (one value from two equivalent algebras); re-run (the
same calculation by other code or in another chapter); same model, one route exact and the other an
approximation of it (a truncation, an expansion, a numerical evaluation, a sampling).
THIS CHAPTER HAS NO INDEPENDENT ROW and says so: every route here is a model of the same teaching
inputs.  Rows whose value depends on a sample carry the history count and the standard error of the
estimator that is compared."""
import json
import math
import os

import numpy as np

import common as c
import model as m
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
V, rows = {}, []
EX = "same model, exact vs approximation"


def add(key, what, a, b, differs, indep, val, unit, extra="", both=None):
    if both is not None:
        extra = (extra + "; " if extra else "") + f"values {both[0]:.12g} and {both[1]:.12g}"
    rows.append([key, what, a, b, differs, indep, val, unit, extra])
    V[key] = val


LINES = c.CBS["lines"]
EPCM, OWN = c.CBS["epcm_fraction"], c.CBS["owner_fraction"]

# 1 cost roll-up: the factorised multiplier against the sum of the cost types
roll = m.rollup(LINES, EPCM, OWN)
direct = sum(v for _, v in LINES)
add("rollup", "base estimate", "direct x (1 + epcm)(1 + owner)", "direct + epcm + owner, added",
    "SHARED: the same six cost lines and the same two fractions, so nothing in the inputs differs. "
    "What it TESTS is the ORDER of the mark-ups: that owner is charged on direct PLUS indirect, which is why "
    "the multiplier is (1 + epcm)(1 + owner) and not 1 + epcm + owner. A wrong order would show here.",
    "consistency", direct * (1 + EPCM) * (1 + OWN) - (roll["direct"] + roll["indirect"] + roll["owner"]), "Mcu",
    both=(direct * (1 + EPCM) * (1 + OWN), roll["direct"] + roll["indirect"] + roll["owner"]))

# 2 class band: the fitted lognormal returns the band it was fitted to
i3 = c.CLS["class_no"].index(3)
sg, med = m.lognormal_from_band(c.CLS["low"][i3], c.CLS["high"][i3], c.CLS["confidence"])
add("band", "class 3 P90 over estimate", "fitted lognormal quantile",
    f"the input {c.CLS['high'][i3]:+.0%}",
    "SHARED: the same band end points and the same z, so nothing in the inputs differs. "
    "What it TESTS is that lognormal_from_band and ln_quantile are EXACT mutual inverses -- a band put in "
    "comes back out at the quantile it was declared to be. It would catch a wrong z or a sign slip in the fit.",
    "consistency", med * math.exp(sg * m.Phiinv(0.9)) - (1 + c.CLS["high"][i3]), "",
    both=(med * math.exp(sg * m.Phiinv(0.9)), 1 + c.CLS["high"][i3]))

# 3 sum of line P80s against the P80 of the sum at rho = 1
n = 200000
rng = np.random.default_rng(6910)
meds = [v for _, v in LINES]
sds = c.UNC["line_log_sd"]
T1 = m.sample_lines(rng, meds, sds, 1.0, n).sum(axis=1)
q, se = m.quantile_batches(T1, 0.8, 20)
sum80 = sum(v * math.exp(s * m.Phiinv(0.8)) for v, s in zip(meds, sds))
add("p80sum", "P80 of the sum, rho = 1", "sum of the six line P80 (exact for comonotone lines)", "sampled P80 of the sum",
    "closed form against sampling the same six lognormals", EX, q - sum80, "Mcu", f"n {n}, batch se {se:.2e} (se of the sampled P80)")
V["p80sum_se"], V["p80sum_n"] = se, n

# 4 standard deviation of the independent sum: closed form against batch sample
T0 = m.sample_lines(rng, meds, sds, 0.0, n).sum(axis=1)
sd_cf = math.sqrt(sum((math.exp(s * s) - 1) * math.exp(s * s) * v * v for v, s in zip(meds, sds)))
bs = [float(b.std(ddof=1)) for b in np.array_split(T0, 20)]
se_sd = float(np.std(bs, ddof=1) / math.sqrt(20))
add("sdsum", "sd of the sum, rho = 0", "sqrt of the sum of lognormal variances", "sample sd",
    "closed form against sampling the same model", EX, float(T0.std(ddof=1)) - sd_cf, "Mcu", f"n {n}, batch se {se_sd:.2e} (se of the sampled sd)")
V["sdsum_se"], V["sdsum_n"] = se_sd, n

# 5 power-law fit: the fitted exponent against the exponent of the generator
S0 = np.array(c.SCL["vendor_sizes_GBq_per_batch"], float)
r_ = np.random.default_rng(int(c.SCL["seed"]))
C0 = c.SCL["truth_C0_Mcu"] * (S0 / c.SCL["truth_S0"]) ** c.SCL["truth_exponent"] * np.exp(c.SCL["noise_log_sd"] * r_.standard_normal(len(S0)))
fit = m.ols_loglog(S0, C0)
add("fit", "fitted exponent n", "least squares on ln C against ln S", "the exponent that generated the six quotes",
    "an estimate from six noisy points against the value that produced them; in units of the fit's standard error", EX,
    (fit["n"] - c.SCL["truth_exponent"]) / fit["se_n"], "se", f"6 quotes, se of n {fit['se_n']:.3f}")

# 6 annuity: closed form against the sum of discounted terms
add("annuity", "annuity factor a(0.08, 20)", "(1 - (1 + r)^-n)/r", "twenty discounted unit payments added",
    "SHARED: the same rate, the same twenty years and the same end-of-year timing. "
    "What it TESTS is the geometric-sum identity itself -- that one closed form replaces twenty additions. "
    "It would catch an off-by-one in the summation limits, which is the usual error here.",
    "consistency", m.annuity(0.08, 20) - sum(1.0 / 1.08 ** t for t in range(1, 21)), "")

# 7 capital recovery factor against the annuity's reciprocal
add("crf", "capital recovery factor crf(0.07, 40)", "r / (1 - (1 + r)^-n)", "1 / annuity(0.07, 40)",
    "SHARED: the same rate and the same forty years. "
    "What it TESTS is that crf is the EXACT reciprocal of the annuity factor and not an approximation of it, "
    "so the two forms may be used interchangeably anywhere in the chapter.",
    "consistency", m.crf(0.07, 40) - 1.0 / m.annuity(0.07, 40), "",
    both=(m.crf(0.07, 40), 1.0 / m.annuity(0.07, 40)))

# 8, 9 Chapter 68 fund keys: the same relations in another chapter.
# Chapter 68 no longer publishes a pv factor of its own (this chapter owns the discounting machinery and
# publishes the factor at all three rates); it carries the factor in the BASIS of its payment key instead.
# So the pv row reads that payment key and inverts the sinking-fund algebra:
#   P/L = r / ((1+r)^T - 1)  =>  1 + r/(P/L) = (1+r)^T  =>  pv = 1 / (1 + r/(P/L)).
_PAY68 = c.H68["fund.payment_over_liability_per_a.base_rate"]["value"]
_PV68 = 1.0 / (1.0 + 0.05 / _PAY68)
add("ch68pv", "pv factor (0.05, 40 a)", "this chapter m.pv",
    "Chapter 68 fund.payment_over_liability_per_a.base_rate, inverted",
    "SHARED: the rate 0.05, the horizon 40 a and the sinking-fund relation itself; two programs in two chapters. "
    "What it TESTS is that the inversion pv = 1/(1 + r/(P/L)) is ALGEBRAICALLY EXACT, because "
    "1 + r/(P/L) = (1+r)^T identically -- which is why Chapter 68 need not publish a pv factor of its own "
    "and may carry it in the basis of its payment key instead.",
    # D-1073: one route is the other ALGEBRAICALLY UNROLLED -- (1+r)^T against
    # 1 + r/(P/L) -- so this is a CONSISTENCY check, not a re-run: a re-run
    # would be the same expression evaluated twice.  The digit-position test
    # (D-1070(a)) does not apply, because neither route is inexact.
    "consistency", m.pv(1, 0.05, 40) - _PV68, "",
    both=(m.pv(1, 0.05, 40), _PV68))
add("ch68pay", "sinking fund payment over liability", "this chapter m.sinking_over_liability", "Chapter 68 fund.payment_over_liability_per_a.base_rate",
    "SHARED: the rate 0.05, the horizon 40 a and the formula r/((1+r)^T - 1); two programs in two chapters. "
    "What it TESTS is that the fund basis has not drifted between the chapter that owns the liability "
    "(Chapter 68) and the chapter that owns the discounting machinery (this one).",
    "re-run", m.sinking_over_liability(0.05, 40) - c.H68["fund.payment_over_liability_per_a.base_rate"]["value"], "1/a",
    both=(m.sinking_over_liability(0.05, 40), c.H68["fund.payment_over_liability_per_a.base_rate"]["value"]))

# 10 cost per dose: Chapter 5's closed form against a ratio of two present values
CAP, FIX, VAR, LIFE = c.C5["capex"], c.C5["fixed"], c.C5["var"], c.C5["life"]
Q0 = c.FDG_DOSES_PER_A
cf = m.cost_per_dose(CAP["B"], FIX["B"], VAR["B"], LIFE["B"], 0.08, Q0)
lv = m.levelized([CAP["B"] * 1e6] + [FIX["B"] * 1e6 + VAR["B"] * Q0] * LIFE["B"], [0.0] + [Q0] * LIFE["B"], 0.08)
add("lcoe", "cost per dose, option B, 0.08", "(capex crf + fixed)/Q + variable", "PV of costs over PV of doses",
    "SHARED: the same capex, fixed and variable costs, the same rate and the same 21-year horizon. "
    "What it TESTS is that the annuity form equals the ratio of two present values -- which holds ONLY because "
    "demand is the same in every year; if it were not, the two routes would legitimately differ and the "
    "annuity form would be the wrong one. So this row is also a check on the flat-demand assumption.",
    "consistency", cf - lv, "cu")

# 11 Chapter 5's printed value
import re
with open(os.path.join(ROOT, "companion", "ch05", "expected", "we5_lcod.txt"), encoding="utf-8") as fh:
    printed = float(re.search(r"^B\s+([0-9]+)\s*$", fh.read(), re.M).group(1))
add("ch5", "cost per dose, option B, 0.08", "this chapter, unrounded", "Chapter 5's printed integer (we5_lcod.txt)",
    "two programs in two chapters; the second is rounded to an integer, so the residual is below 0.5", "re-run", cf - printed, "cu",
    both=(cf, printed))

# 12 the break-even price has zero NPV
costs = [CAP["B"] * 1e6] + [FIX["B"] * 1e6 + VAR["B"] * Q0] * LIFE["B"]
doses = [0.0] + [Q0] * LIFE["B"]
net = [lv * u - cc for u, cc in zip(doses, costs)]
add("npv0", "NPV at the levelized price", "price from the ratio of PVs", "NPV of price x doses - costs",
    "SHARED: the same cost flows, the same dose profile and the same rate; nothing in the inputs differs. "
    "What it TESTS is that the price taken from the ratio of present values really zeroes the NPV, i.e. that "
    "levelized() inverts the NPV definition exactly. The residual is reported as a fraction of the PV of costs "
    "so that it can be read as a relative, not an absolute, closure.",
    "consistency", m.npv(net, 0.08) / sum(cc / 1.08 ** t for t, cc in enumerate(costs)), "(of PV of costs)")

# 13 decay chain: closed exponential against a fourth-order Runge-Kutta solution of dN/dt = -lambda N
T12 = c.HALF_LIFE_F18_MIN
lam = math.log(2) / T12                 # per min
t_end = c.CAM["synthesis_min"] + 60.0 * c.CAM["transport_h"]
steps = 200
h = t_end / steps
N_ = 1.0
for _ in range(steps):
    k1 = -lam * N_
    k2 = -lam * (N_ + 0.5 * h * k1)
    k3 = -lam * (N_ + 0.5 * h * k2)
    k4 = -lam * (N_ + h * k3)
    N_ += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
exp_f = m.decay_factor(c.CAM["synthesis_min"] / 60.0, T12) * m.decay_factor(c.CAM["transport_h"], T12)
add("decay", "decay over synthesis and transport", "product of two 2^(-t/T) factors", "RK4 integration of dN/dt = -lambda N, 200 steps",
    "closed form against a numerical solution of the differential equation", EX, exp_f - N_, "")

# 14 lattice against Black-Scholes
La = c.LAT
delta = 1.0 / m.annuity(c.RT["high"], c.STG["life_a"])
bsv = m.bs_call(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], c.RT["risk_free"], delta)
eu = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], c.RT["risk_free"], delta, 800, False)[0]
add("crr", "European call, 800 steps", "Black-Scholes closed form", "Cox-Ross-Rubinstein lattice, 800 steps",
    "a continuous-time formula against a discrete recursion of the same model", EX, eu - bsv, "Mcu", "n 800 steps (a discretisation, no sampling)")
V["crr_steps"] = 800

# 16 Chapter 62: planned length and Monte Carlo mean re-run
NET = m.Net(c.M62C.TASKS)
Lplan = float(NET.lengths(NET.dur[None, :])[0][0])
add("ch62len", "planned chain length", "array forward pass (this chapter)", "Chapter 62 key chain.length_days",
    "vectorised forward pass against Chapter 62's forward-backward pass; the same network", "re-run", Lplan - c.H62["chain.length_days"]["value"], "d",
    both=(Lplan, c.H62["chain.length_days"]["value"]))
import random
rnd = random.Random(int(c.M62C.CH["mc_seed"]))
lens = []
for _ in range(int(c.M62C.CH["mc_n"])):
    tt = [(nm, d * math.exp(c.M62C.CH["dur_logsd"] * rnd.gauss(0.0, 1.0)), p) for nm, d, p in c.M62C.TASKS]
    lens.append(c.M62.cpm(tt)[1])
add("ch62mc", "Monte Carlo mean length, Chapter 62's seed", "this chapter's loop", "Chapter 62 chain_mc_mean",
    "the same seed, the same loop: the identical stream is reproduced, so the residual is zero by construction", "re-run",
    float(np.mean(lens)) - c.V62["chain_mc_mean"], "d", f"n {int(c.M62C.CH['mc_n'])}", both=(float(np.mean(lens)), c.V62["chain_mc_mean"]))

# 17 vectorised sample against Chapter 62's loop: two samples of one mean
rg = np.random.default_rng(6911)
D = NET.dur[None, :] * np.exp(c.M62C.CH["dur_logsd"] * rg.standard_normal((n, 18)))
Lv, _ = NET.lengths(D)
mv, sv = m.mean_se(Lv)
s62 = c.V62["chain_mc_se"]
add("mcmean", "mean project length, two samples", f"{n} histories, numpy", "Chapter 62's 20000 histories, python loop",
    "different random numbers and different code for one model: each is a sampled estimate, compared in the combined standard error", "re-run",
    (mv - c.V62["chain_mc_mean"]) / math.hypot(sv, s62), "se", f"n {n} (se {sv:.3f} d) and n {int(c.V62['chain_mc_n'])} (se {s62:.3f} d)")

# 18 merge: exact mean of the later of two against sampling
s_ = 0.25
ex = 180.0 * math.exp(0.5 * s_ ** 2) * 2.0 * m.Phi(s_ / math.sqrt(2.0))
mx = (180.0 * np.exp(s_ * rg.standard_normal((n, 2)))).max(axis=1)
mm, sm = m.mean_se(mx)
add("merge", "mean of the later of two parallel items", "2 d e^(s^2/2) Phi(s/sqrt 2)", "sampled mean of the maximum",
    "closed form against sampling the same two lognormals", EX, mm - ex, "d", f"n {n}, se {sm:.3f} d (se of the sampled mean)")
V["merge_se"], V["merge_n"] = sm, n

# 19 the date to announce: lognormal fit against the sample quantile
q50, _s50 = m.quantile_batches(Lv, 0.5, 20)
q90, _s90 = m.quantile_batches(Lv, 0.9, 20)
frac = c.DLY["standby_Mcu_per_d"] / (c.DLY["standby_Mcu_per_d"] + c.DLY["early_cost_Mcu_per_d"])
sgf = math.log(q90 / q50) / m.Phiinv(0.9)
d_fit = q50 * math.exp(sgf * m.Phiinv(frac))
d_smp, s_smp = m.quantile_batches(Lv, frac, 20)
add("dstar", "date to announce, fractile 2/3", "lognormal fitted to P50 and P90", "sample quantile at 2/3",
    "a two-parameter fit of the length against the sample's own quantile; the fit is an approximation of the simulated length", EX,
    d_fit - d_smp, "d", f"n {n}, batch se {s_smp:.3f} d (se of the sample quantile)")
V["dstar_se"], V["dstar_n"] = s_smp, n

# 20 decision tree: base-scenario PV, hand formula against the tree code
import l_opt as O
a20 = m.annuity(c.RT["high"], c.STG["life_a"])
hand = -c.STG["large"]["capex_Mcu"] + (c.STG["value_per_dose_cu"] / 1e6 * min(c.STG["scenarios"]["base"][1], c.STG["large"]["K"]) - c.STG["large"]["fixed_Mcu"]) * a20
add("tree", "large plan, base scenario PV", "annual margin x annuity - capex", "year-by-year sum in the tree code",
    "SHARED: the same capex, margin, rate and twenty years. "
    "What it TESTS is that the annuity product the lesson writes by hand and the year-by-year loop the tree "
    "code actually runs are the same sum -- so the tree's branch values can be read against the hand formula. "
    "It would catch a year-zero or year-one slip inside the loop.",
    "consistency", hand - O.V["base"]["large"], "Mcu")

# 21 allocation: the shares add back to the cost
import l_fcr as F
A_, B_, C_, D_, E_ = F.elements(0.08)
shared = A_ + B_ + C_ + D_
tot = sum(shared * k / sum(c.FCR["key_space_time"]) for k in c.FCR["key_space_time"]) + E_
add("alloc", "allocated costs add to the full cost", "sum over four missions", "A + B + C + D + E",
    "SHARED: one cost pool and one allocation key; nothing in the inputs differs. "
    "What it TESTS is that the four mission shares plus the mission-specific element E add back to the full "
    "cost, so the key neither loses nor double-counts cost. This is the property that makes an allocation "
    "argument legitimate at all, and it is the first thing a mission that dislikes its share will attack.",
    "consistency", tot - (A_ + B_ + C_ + D_ + E_), "Mcu/a",
    both=(tot, A_ + B_ + C_ + D_ + E_))

# 22 NEA example: with a vanishing rate the annuities become straight lines
nw, nl, ow, ol = c.NEA["new_Mmoney"], c.NEA["new_life_a"], c.NEA["old_Mmoney"], c.NEA["old_life_a"]
r0 = 1e-9
add("nea0", "250/40 against 31/5 at a vanishing rate", "amount x crf(r -> 0)", "straight-line amount / life",
    "the limit of the annuity form against the undiscounted ratio; r = 1e-9 stands for zero", EX,
    (nw * m.crf(r0, nl) / (ow * m.crf(r0, ol))) - (nw / nl) / (ow / ol), "")

# 23 discounted age replacement in the zero-rate limit against Chapter 66's cost rate
BT = c.data.reg("psa.bathtub")
eta, kk = BT["weibull_eta_h"], BT["weibull_k"]
cfr = c.data.reg("ops66.policy")["cost_ratio"]
T66 = c.M66.age_opt(eta, kk, cfr)[0]
low = m.disc_age_eac(T66, eta, kk, 1.0, cfr, 1e-8 / 6000.0) 
add("disc0", "age-replacement cost rate at rate -> 0", "discounted EAC at a rate of 1e-8 a-1", "Chapter 66 age_cost_rate",
    "a discounted renewal formula in its zero-rate limit against the undiscounted ratio of expected cost to expected life", EX,
    low - c.M66.age_cost_rate(T66, eta, kk, cfr), "per h")

# 24 Chapter 66's saving against run to failure
sv_ = 1.0 - c.M66.age_cost_rate(T66, eta, kk, cfr) / c.M66.run_to_failure_rate(eta, kk, cfr)
add("ch66", "saving against run to failure", "this chapter's call to Chapter 66's functions", "Chapter 66 key policy.saving_against_run_to_failure",
    "two programs in two chapters; the same relation", "re-run", sv_ - c.H66["policy.saving_against_run_to_failure"]["value"], "",
    both=(sv_, c.H66["policy.saving_against_run_to_failure"]["value"]))

# 26 IRR: NPV at the internal rate
fl = [-8.0] + [1.2] * 20
ir = m.irr(fl)
add("irr", "internal rate of return", "bisection on NPV(r) = 0", "NPV evaluated at the answer",
    "SHARED: the same twenty-one cash flows; nothing in the inputs differs. "
    "What it TESTS is that the bisection really converged -- that the root it returns zeroes the NPV it was "
    "solving, rather than stopping on a tolerance that the lesson never states. A bracketing or tolerance "
    "error would show here and nowhere else in the chapter.",
    "consistency", m.npv(fl, ir), "Mcu")

UNITS = {r[0]: r[7] for r in rows}
rep = Report()
rep.line("Chapter 69 checks: what each pair of routes differs by")
for key, what, a, b, d, ind, val, unit, extra in rows:
    rep.line(f"{key}: {val:+.3e} {unit}  [{ind}]")
    if extra:
        rep.line(f"    {extra}")
if MAIN:
    rep.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch69", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"values": V, "units": UNITS, "rows": rows}, fh, indent=1, ensure_ascii=False)
