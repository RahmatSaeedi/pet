"""Lesson c-fail: the four-way split of channel failures, the Markov star chain
and the effect of de-energise-to-trip. Also the channel unavailability."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
ls, ldd, ldu = c.LAM_S, c.LAM_DD, c.LAM_DU
lt = ls + ldd + ldu
r.line("one trip channel (register A-1040, A-1041, tag c)")
r.kv("lambda_S spurious (safe)", ls, ".3e", "1/h")
r.kv("lambda_DD dangerous detected", ldd, ".3e", "1/h")
r.kv("lambda_DU dangerous undetected", ldu, ".3e", "1/h")
r.kv("lambda total", lt, ".3e", "1/h")
r.kv("diagnostic coverage DC", ldd / (ldd + ldu), ".4f")
r.kv("safe failure fraction SFF", (ls + ldd) / lt, ".4f")
r.line()
r.line("star chain: states OK, S (tripped, under repair), DD, DU")
mu_s = 1.0 / c.MTTR
mu_dd = 1.0 / c.MTTR
mu_du = 2.0 / c.T_PROOF
lam = np.array([ls, ldd, ldu])
mu = np.array([mu_s, mu_dd, mu_du])
pi0 = 1.0 / (1.0 + (lam / mu).sum())
pi = pi0 * lam / mu
r.line("balance: pi_i = pi_OK lambda_i / mu_i, then normalise")
r.kv("mu_DU = 2 / T_proof", mu_du, ".4e", "1/h")
r.kv("pi_OK", pi0, ".6f")
r.kv("pi_S  (spurious, under repair)", pi[0], ".4e")
r.kv("pi_DD (detected, under repair)", pi[1], ".4e")
r.kv("pi_DU (hidden)", pi[2], ".4e")
r.kv("lambda_DU T/2", ldu * c.T_PROOF / 2, ".4e")
r.kv("channel cannot trip: pi_DD + pi_DU", pi[1] + pi[2], ".4e")
q_ch = m.channel_unavailability(ldu, ldd, c.T_PROOF, c.MTTR)
r.kv("lambda_DU T/2 + lambda_DD MTTR", q_ch, ".4e")
r.line()
r.line("exact periodic test, instantaneous perfect proof test")
x = ldu * c.T_PROOF
exact = 1 + math.expm1(-x) / x
r.kv("x = lambda_DU T", x, ".5f")
r.kv("mean hidden unavailability, exact", exact, ".5e")
r.kv("lambda_DU T / 2", x / 2, ".5e")
r.kv("relative gap of the approximation", (x / 2 - exact) / exact, ".3e")
r.line()
r.line("de-energise-to-trip: a fraction f of the dangerous undetected faults")
r.line("(open circuit, lost supply) becomes a spurious trip instead")
for f in (0.0, 0.3, 0.6, 0.9):
    ldu2, ls2 = ldu * (1 - f), ls + ldu * f
    q2 = ldu2 * c.T_PROOF / 2 + ldd * c.MTTR
    r.line(f"f={f:3.1f}  lambda_DU={ldu2:.3e}  lambda_S={ls2:.3e}  "
           f"q={q2:.3e}  spurious/a={ls2*c.HOURS_PER_YEAR:.4f}")
r.save(c.out("l_split"))
c.publish(q_channel=q_ch, pi_du=pi[2], pi_dd=pi[1], exact_hidden=exact, approx_hidden=x/2)
