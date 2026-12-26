"""Lesson h-rbd: from two sources to frequencies of total loss, each with its condition;
the same questions with the published recovery times (A-1741, b)."""
import json
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

r = Report()
kv = r.kv
q, lam = c.PSA["edg_fts"], c.PSA["edg_ftr_per_h"]
tau = c.REC["offsite_tau_h"]; mu = 1 / tau
f0 = c.IE["loop_per_a"]
Tb = c.UPS["autonomy_h"]


def Phi(x):
    return .5 * (1 + math.erf(x / math.sqrt(2)))


def freqs(q=q, lam=lam, f=f0):
    ever = q + (1 - q) * lam / (lam + mu)
    return {"start": f * q, "ever": f * ever, "battery": f * ever * math.exp(-Tb / tau),
            "end24": f * m.blackout_prob_given_loop(q, lam, 24.0, tau)}


F = freqs()
kv("loss of supply", f0, ".2f", "/a")
kv("diesel does not start", F["start"], ".3e", "/a")
kv("dark at any time", F["ever"], ".3e", f"/a, once in {1 / F['ever']:.0f} a")
kv("P(dark | loss)", F["ever"] / f0, ".5f")
kv("dark longer than the battery (2 h)", F["battery"], ".3e", f"/a, once in {1 / F['battery']:.0f} a")
kv("dark at 24 h", F["end24"], ".3e", f"/a, once in {1 / F['end24']:.0f} a")
kv("ratio any time / at 24 h", F["ever"] / F["end24"], ".0f")
kv("grid still off at 24 h, model", math.exp(-6), ".5f")
kv("P(diesel out at 24 h)", m.blackout_prob_given_loop(q, lam, 24., tau) * math.exp(6), ".4f")
kv("with 1 per year (Ch 37 event list)", freqs(f=1.0)["ever"], ".2e", "/a")
q2 = m.beta_parallel_2(q, c.BETA5)
kv("two diesels, both fail to start", f"{q2:.3e}; independent {q * q:.0e}; f {f0 * q2:.2e} /a")
r.line()
# simulation of the three conditions, a check of the closed forms
rng = np.random.default_rng(5253); N = 20_000_000
g = rng.exponential(tau, N); ff = np.where(rng.random(N) < q, 0.0, rng.exponential(1 / lam, N))
for nm, ok, ref in [("ever", ff < g, F["ever"]), ("battery", (g - ff) > Tb, F["battery"])]:
    p = ok.mean(); se = math.sqrt(p * (1 - p) / N)
    kv(f"simulated {nm}", f"{f0 * p:.3e}; {(p - ref / f0) / se:+.2f} se, n {N}")
r.line()
L = c.R("loop_published")
kv("published events, rate", f"{sum(L['events'])}, {sum(L['events']) / L['reactor_years']:.4f} per reactor-year")
tot = sum(L["events"])
for t in (2.0, 4.0, 8.0, 24.0):
    pub = sum(k * (1 - Phi((math.log(t) - a) / s)) for k, a, s in zip(L["events"], L["mu"], L["sigma"])) / tot
    kv(f"still off after {t:.0f} h: model, published", f"{math.exp(-t / tau):.4f}, {pub:.4f}, x {pub / math.exp(-t / tau):.1f}")
for ty, a, s in zip(L["types"], L["mu"], L["sigma"]):
    kv(f"  {ty}: median, mean, >24 h", f"{math.exp(a):.2f}, {math.exp(a + s * s / 2):.2f} h, {1 - Phi((math.log(24) - a) / s):.3f}")
pub = lambda t: sum(k * (1 - Phi((math.log(t) - a) / s)) for k, a, s in zip(L["events"], L["mu"], L["sigma"])) / tot
rate = tot / L["reactor_years"]
kv("dark at 24 h: 0.2 /a, published tail", f0 * pub(24.) * .0337, ".2e", "/a")
kv("dark at 24 h: published rate and tail", rate * pub(24.) * .0337, ".2e", "/a")
write_csv("diagrams/data/ch52-tail.csv", ["t", "model", "pub"], [[t, math.exp(-t / tau), pub(t)] for t in np.linspace(.05, 30, 120)])
json.dump(F, open(c.out("l_loss").replace(".txt", ".json"), "w", newline="\n"), indent=1)
r.save(c.out("l_loss"))
