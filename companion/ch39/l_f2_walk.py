"""Lesson f2: why a Gaussian.  Random walks of N particles (each step an
independent Gaussian displacement of variance 2 K dt per axis) give a cloud
whose variance is 2 K tau.  Printed: sample variance with ITS OWN standard
error sigma^2 sqrt(2/(N-1)), the ground-level fraction with its binomial
standard error, and N."""
import math

import numpy as np

import common as c
from common import Report

K, H, tau, nsteps, N = 10.0, 30.0, 20.0, 40, 2_000_000
dt = tau / nsteps
rng = np.random.default_rng(c.reg("uncertainty.gsd")["seed"])
y = np.zeros(N)
z = np.full(N, H)
sd = math.sqrt(2.0 * K * dt)
for _ in range(nsteps):
    y += rng.normal(0.0, sd, N)
    z += rng.normal(0.0, sd, N)
    z = np.abs(z)                              # reflecting ground
r = Report()
r.line("Random walk, %d particles, %d steps, sigma = sqrt(2 K tau) = %.3f m"
       % (N, nsteps, math.sqrt(2 * K * tau)))
var_th = 2.0 * K * tau
vy = y.var(ddof=1)
se_v = vy * math.sqrt(2.0 / (N - 1))
r.kv("var(y) theory", var_th, ".4f", "m2")
r.kv("var(y) sample", vy, ".4f", "m2")
r.kv("standard error of that variance", se_v, ".4f", "m2")
r.kv("(sample - theory) / se", (vy - var_th) / se_v, ".3f")
r.line()
sz = math.sqrt(var_th)
lo = 10.0
p_th = 0.5 * (math.erf((lo - H) / (sz * math.sqrt(2))) + 1.0) \
    - 0.5 * (math.erf((-lo - H) / (sz * math.sqrt(2))) + 1.0) \
    + 0.5 * (math.erf((lo + H) / (sz * math.sqrt(2))) + 1.0) \
    - 0.5 * (math.erf((-H) / (sz * math.sqrt(2))) + 1.0) - 0.0
# fraction of mass below z = lo for the reflected Gaussian = P(|X| < lo), X ~ N(H, sz)
p_th = 0.5 * (math.erf((lo - H) / (sz * math.sqrt(2))) - math.erf((-lo - H) / (sz * math.sqrt(2))))
p_mc = float((z < lo).mean())
se_p = math.sqrt(p_mc * (1 - p_mc) / N)
r.kv("P(z < 10 m) theory", p_th, ".6f")
r.kv("P(z < 10 m) walk", p_mc, ".6f")
r.kv("standard error (binomial)", se_p, ".6f")
r.kv("(walk - theory) / se", (p_mc - p_th) / se_p, ".3f")
r.line("particles N = %d; a fixed seed; the two z-scores are the check" % N)
c.save(r, "l_f2_walk")
