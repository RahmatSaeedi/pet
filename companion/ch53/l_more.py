"""Further numbers of the lessons: votes tested together, partial common causes, two groups,
a layer in the command path, real filters in a loop, the price of averaging, the narrower
region, the drift of the wrong rate, defect removal, sums of clock and calibrator.
All inputs are the teaching values of the register group ictl."""
import math
import textwrap

import numpy as np

import common as c
import model as m
from homayoun.report import Report


class Wrapped(Report):
    """Long text lines are folded; numbers are not touched."""

    def line(self, text=""):
        for part in textwrap.wrap(str(text), 78, subsequent_indent="    ", drop_whitespace=False) or [""]:
            super().line(part)
        return self


r = Wrapped()
q = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
lam, T, b, H = c.LAM_DU, c.T_PROOF, c.BETA, c.HOURS_PER_YEAR
r.line("votes: square of the mean, and mean over the interval when tested together (hidden part)")
rows = []
for nm, n, k in (("1oo1", 1, 1), ("1oo2", 2, 1), ("2oo2", 2, 2), ("2oo3", 3, 2), ("1oo3", 3, 1), ("2oo4", 4, 2), ("1oo4", 4, 1)):
    tog = m.mean_missed_trip_periodic(lam, T, n, k)
    togb = m.mean_missed_trip_periodic((1 - b) * lam, T, n, k) + b * q if n > 1 else q
    rows.append([nm, m.missed_trip(q, n, k), tog, m.missed_trip_beta(q, n, k, b) if n > 1 else q, togb,
                 m.spurious_rate_beta(c.LAM_S, c.MTTR, n, k, c.BETA_S) * H])
r.table(["koon", "indep", "together", "beta", "beta tog.", "spur 1/a"], rows, ["", ".3e", ".3e", ".3e", ".3e", ".4f"], [6, 10, 10, 10, 10, 9])
R = {x[0]: x for x in rows}
r.kv("terms of 2oo3 with beta: pairs, common", "%.3e, %.3e" % (3 * ((1 - b) * q) ** 2, b * q))
for i, nm in ((3, "square of the mean"), (4, "tested together")):
    r.kv("break-even 1oo2 / 2oo3, " + nm, (R["1oo2"][5] - R["2oo3"][5]) / (0.3 * (R["2oo3"][i] - R["1oo2"][i])), ".0f")
r.kv("hours a year not ready", q * H, ".1f")
r.line()
r.line("partial common cause (multiple Greek letters, gamma = 0.5)")
g = 0.5
q1, q2, q3 = (1 - b) * q, b * (1 - g) * q / 2, b * g * q
r.kv("2oo3", 3 * q1 ** 2 + 3 * q2 + q3, ".3e")
r.kv("1oo3", q1 ** 3 + 3 * q1 * q2 + q3, ".3e")
r.line()
w = c.CCF["weights"]; rm = c.CCF["removed_by_diversity"]
left = {k: w[k] * (1 - rm[k]) for k in w}
bp = b * sum(left.values())
r.kv("part of beta left by diversity", sum(left.values()), ".3f")
r.kv("beta between the groups", bp, ".4f")
r.kv("environment and maintenance in what is left", (left["environment"] + left["maintenance"]) / sum(left.values()), ".3f")
qg = m.missed_trip_beta(q, 2, 1, b)
r.kv("one group", qg, ".3e")
r.kv("two groups", qg ** 2 + bp * qg, ".3e")
r.kv("2oo4 same type over two groups", R["2oo4"][3] / (qg ** 2 + bp * qg), ".1f")
sg = m.spurious_rate_beta(c.LAM_S, c.MTTR, 2, 1, c.BETA_S) * H
r.kv("spurious 1/a: two groups, separate; with beta' common", "%.3f, %.3f" % (2 * sg, 2 * sg - bp * c.LAM_S * H))
r.line()
ql = c.GV["layer_series_lam_per_h"] * T / 2
r.kv("layer q", ql, ".5f")
r.kv("own layer in each channel, 2oo3", m.missed_trip_beta(q + ql, 3, 2, b), ".3e")
r.kv("one layer for all, 2oo3", R["2oo3"][3] + ql, ".3e")
r.line()
r.line("channel: coverage 0.9; repair of a month (730 h); 2oo3 with the control sensor failed")
r.kv("q at coverage 0.9", 0.4e-6 * T / 2 + 3.6e-6 * c.MTTR, ".3e")
r.kv("q with repair 730 h", lam * T / 2 + c.LAM_DD * 730, ".3e")
r.kv("sensor failed in one of three: 2q and ratio", "%.4f, %.0f" % (2 * q, (1 - (1 - q) ** 2) / R["2oo3"][1]))
tol = [0.1 * v for v in c.RESP.values()]
r.kv("tolerances of 10 % combined", m.srss(tol), ".3f", "s")
topt = m.t_opt_single(lam, c.T_TEST)
r.kv("interval of the least sum, value there, value at T", "%.0f, %.2e, %.2e" % (topt, lam * topt / 2 + 1 / topt, lam * T / 2 + 1 / T))
r.kv("spurious 2oo3: years between, independent and with beta", "%.0f, %.0f" % (1 / (m.spurious_rate(c.LAM_S, c.MTTR, 3, 2) * H), 1 / R["2oo3"][5]))
x = np.linspace(0, 1, 300001)
ph = [(x + k / 3) % 1.0 for k in range(3)]
st = float(np.trapezoid(ph[0] * ph[1] + ph[0] * ph[2] + ph[1] * ph[2], x))
r.kv("tests a third of T apart, over tested together", st, ".4f")
r.kv("  2oo3 then", st * (lam * T) ** 2, ".2e")
r.line()
r.line("faulty first formula of the spurious rate (without the factor of the joining channel)")
LS, MT = 1.0e-3, 20.0
rng = np.random.default_rng(5301)
p = m.tripped_fraction(LS, MT)
for nm, n, k in (("1oo2", 2, 1), ("2oo2", 2, 2), ("2oo3", 3, 2)):
    sim, se = m.simulate_spurious(LS, MT, n, k, 2.0e5, rng, 300)
    ex = m.spurious_rate(LS, MT, n, k)
    r.line("%s simulated %.4e se %.2e; right %.4e (%+.2f se); faulty %.4e (%+.2f se)" % (nm, sim, se, ex, (sim - ex) / se, ex / (1 - p), (sim - ex / (1 - p)) / se))
r.line()
r.line("loop: two more steps of delay by a pure delay, a mean of five, a first-order filter")


def radius(gain, d, num, den):
    """x[k+1] = x[k] - g y[k-d], y = num/den (in 1/z) applied to x."""
    # (z - 1) den z^(d) ... + g num: polynomials in descending powers of z
    a = np.polymul(np.polymul([1.0, -1.0], den), [1.0] + [0.0] * d)
    return float(np.max(np.abs(np.roots(np.polyadd(a, gain * np.asarray(num))))))


def crit(d, num, den):
    lo, hi = 1e-6, 5.0
    grid = np.linspace(0.005, 3.0, 600)
    first = next(g_ for g_ in grid if radius(g_, d, num, den) > 1.0)
    lo, hi = first - 0.005, first
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if radius(mid, d, num, den) <= 1 else (lo, mid)
    return lo


mean5 = ([0.2] * 5, [1.0, 0, 0, 0, 0])
a1 = 2.0 / 3.0                                          # mean delay a/(1-a) = 2 steps
first = ([1 - a1, 0.0], [1.0, -a1])
for nm, d, (num, den) in (("pure delay", 3, ([1.0], [1.0])), ("mean of five", 1, mean5), ("first order", 1, first)):
    r.line("%-14s critical gain %.3f; largest root at g = 0.5: %.3f" % (nm, crit(d, num, den), radius(0.5, d, num, den)))
r.kv("d = 1: amplitude per step at g = 0.5", math.sqrt(0.5), ".3f")
r.kv("pi/(2d+1) against the formula, d = 4", "%.3f, %.3f" % (math.pi / 9, m.loop_critical_gain(4)))
r.line()
S = c.SP
terms = [S[k] for k in ("ref_accuracy_2s", "calibration_2s", "drift_2s_at_ref_interval", "temperature_2s", "process_2s", "rack_2s", "as_left_2s")]
sr = m.srss(terms); sig = sr / 2; dyn = S["ramp_au_per_s"] * sum(c.RESP.values()); bias = S["bias_known"]
tl = S["al_au"] - sr - bias - dyn
unseen = m.srss([S["temperature_2s"], S["process_2s"], S["rack_2s"]])
bench = m.srss([S["ref_accuracy_2s"], S["calibration_2s"], S["drift_2s_at_ref_interval"], S["as_left_2s"]])
r.line("trip level: the two questions of the bench test")
r.kv("moved as expected? between", "%.2f and %.2f" % (tl - bench, tl + bench))
r.kv("errors not seen on the bench", unseen, ".3f")
r.kv("  with bias and advance", unseen + bias + dyn, ".3f")
r.kv("quantity stays below the limit if found at most", S["al_au"] - unseen - bias - dyn, ".3f")
r.kv("  bias seen on the bench", S["al_au"] - unseen - dyn, ".3f")
b2 = m.srss([bench, S["rack_2s"]])
r.kv("bench sum with the comparison unit; band", "%.3f; %.2f to %.2f" % (b2, tl - b2, tl + b2))
for k in (1, 2, 3):
    r.line("%d standard deviations: E_c = %.2f, beyond on one side %.2f %%" % (k, k * sig + bias, 100 * m.q_normal(k)))
r.kv("drift: share of the squares; fall of the sum when halved", "%.1f %%, %.1f %%" % (100 / sr ** 2, 100 * (1 - math.sqrt(sr ** 2 - 0.75) / sr)))
r.kv("rate twice the design rate: beyond the limit by", dyn, ".2f")
r.kv("rate factor of a channel without error", (S["al_au"] - tl) / dyn, ".2f")
r.line()
r.line("window: independent readings a second, averaging of four")


def z_of(pr):
    lo, hi = 0.0, 12.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if m.q_normal(mid) > pr else (lo, mid)
    return lo


def best(U, W, s):
    t = np.arange(95.0, 100.5, 0.001)
    return min(m.q_normal((U - x) / s) + 1 - m.q_normal((W - x) / s) for x in t)


sn, sec = S["noise_sigma_au"], 3.15576e7
U0 = S["al_au"] - dyn
for nm, rate, nav, late in (("one a second", 1, 1, 0.0), ("ten a second", 10, 1, 0.0), ("mean of four, delay counted", 1, 4, 1.5), ("mean of four, delay forgotten", 1, 4, 0.0)):
    z = z_of(S["spurious_target_per_a"] / (rate * sec))
    W = S["normal_max_au"] + z * sn / math.sqrt(nav)
    U = U0 - S["ramp_au_per_s"] * late
    r.line("%-30s z %.2f  W %.2f  U %.2f  width %.2f = %.2f sigma  least sum %.3f" % (nm, z, W, U, U - W, (U - W) / sig, best(U, W, sig)))
sg2 = m.srss([v for i, v in enumerate(terms) if i != 4]) / 2
r.kv("fluctuation 0.6 taken out: sigma, least sum", "%.3f, %.3f" % (sg2, best(U0, S["normal_max_au"] + z_of(0.1 / sec) * sn, sg2)))
r.kv("least sum of 5 % needs a width of", 2 * 1.959964, ".2f", "sigma")
f = 0.18
r.kv("18 % of channels: 2oo3, 1oo2", "%.3f, %.3f" % (3 * f * f * (1 - f) + f ** 3, 1 - (1 - f) ** 2))
r.line()
r.line("software: the region of the lesson, and a narrower one, in a uniform test of 2995")
for wd in (0.002, 0.0009):
    real = 0.8 * wd / 0.10 + 0.2 * wd
    r.line("width %.4f: uniform %.4f, survives with chance %.4f, real use %.4f, ratio %.1f" % (wd, wd, (1 - wd) ** 2995, real, real / wd))
r.kv("failure-free hours for 1e-5 /h at 95 %", m.failure_free_hours(1e-5, .95), ".0f")
r.kv("  years", m.failure_free_hours(1e-5, .95) / H, ".1f")
r.line()
r.line("records")
r.kv("clock 1.25 % with calibrator 2 %", m.srss([1.255, 2.0]), ".2f", "%")
sh = [0.28, 0.22, 0.18, 0.14, 0.10, 0.08]
r.kv("sum of six doses, 2 % each: standard deviation", 2 * m.srss(sh), ".2f", "%")
r.kv("  chance that a right balance is beyond 1 %", 100 * 2 * m.q_normal(1 / (2 * m.srss(sh))), ".0f", "%")
r.kv("lot with 1 % faults rejected by n = 59", 100 * (1 - .99 ** 59), ".0f", "%")
for N, bad, n in ((100, 5, 45), (60, 3, 38), (2000, 100, 58)):
    pr = math.comb(N - bad, n) / math.comb(N, n); pr1 = math.comb(N - bad, n - 1) / math.comb(N, n - 1)
    r.line("N %d, %d faulty: n = %d gives %.4f, n - 1 gives %.4f" % (N, bad, n, pr, pr1))
r.line()
r.line("seven errors added at random: chance beyond the two-sigma sum, one side")
rng = np.random.default_rng(5353)
NS, CH = 20_000_000, 1_000_000
sd = [t / 2 for t in terms]
lim = 2 * m.srss(sd)
hit = {"normal": 0, "uniform": 0}
for _ in range(NS // CH):
    hit["normal"] += int((sum(s * rng.standard_normal(CH) for s in sd) > lim).sum())
    hit["uniform"] += int((sum(s * math.sqrt(12) * (rng.random(CH) - .5) for s in sd) > lim).sum())
for nm, h in hit.items():
    p = h / NS
    r.line("%-8s %.3f %% (se %.3f)" % (nm, 100 * p, 100 * math.sqrt(p * (1 - p) / NS)))
r.kv("normal tail", 100 * m.q_normal(2), ".3f", "%")
r.line()
r.line("example 7: half the common cause, or half the interval")
q = m.channel_unavailability(1.6e-6, 2.4e-6, 4380, 8) if hasattr(m, "channel_unavailability") else 3.5232e-3
for b in (0.1, 0.05):
    r.line("beta %.2f: %.3e" % (b, 4 * ((1 - b) * q) ** 2 + b * q))
r.save(c.out("l_more"))
