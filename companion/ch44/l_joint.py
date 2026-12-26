"""Lesson d-joint: several dimensions at once. Joint accommodation when each
dimension is accommodated between P5 and P95 (z = -1.645 .. +1.645)."""
import math

import common as c
import model as m
from homayoun.report import Report

A = c.R("anthropometry")
rho0, N, seed = A["rho_dims"], A["mc_n"], A["seed"]
z = 1.6448536269514722
r = Report()
single = m.Phi(z) - m.Phi(-z)
r.kv("one dimension, P5..P95", single, ".6f")
r.line()
r.line("two dimensions, both inside P5..P95: exact integral against Monte Carlo")
r.line("rho    exact     MC      se(MC)   diff/se   independent 0.9^2")
for rho in (0.0, 0.3, 0.5, 0.8, 0.95):
    ex = m.biv_box(rho, -z, z)
    p, se = m.biv_box_mc(rho, -z, z, N, seed)
    r.line(f"{rho:4.2f}  {ex:.5f}  {p:.5f}  {se:.5f}  {(p - ex) / se:7.2f}   {single ** 2:.5f}")
    if rho == rho0:
        c.publish(joint_exact_rho08=ex, joint_mc_rho08=p, joint_mc_se=se, joint_mc_n=N)
r.line()
r.line("the five rows above share ONE random stream (common random numbers).")
r.line("same cell rho=0.8, 100000 draws, twelve different seeds, z=(MC-exact)/se:")
ex8 = m.biv_box(0.8, -z, z)
zs = []
for sd in range(101, 113):
    p, se = m.biv_box_mc(0.8, -z, z, 100000, sd)
    zs.append((p - ex8) / se)
r.line("  " + " ".join(f"{v:5.2f}" for v in zs[:6]))
r.line("  " + " ".join(f"{v:5.2f}" for v in zs[6:]))
mz = sum(zs) / len(zs)
sz = math.sqrt(sum((v - mz) ** 2 for v in zs) / (len(zs) - 1))
r.kv("mean z over seeds", mz, ".3f")
r.kv("spread of z (should be about 1)", sz, ".3f")
r.line()
r.line("the exact value is itself a trapezoid sum; its convergence (rho=0.8):")
prev = None
for nn in (501, 1001, 2001, 4001, 8001):
    v = m.biv_box(0.8, -z, z, n=nn)
    r.line(f"  nodes {nn:5d}: {v:.8f}" + ("" if prev is None else f"   change {v - prev:+.2e}"))
    prev = v
r.line("rho=0: the integral must equal 0.9^2 exactly; its error:")
r.kv("  trapezoid minus 0.81 at 4001 nodes", m.biv_box(0.0, -z, z) - single ** 2, ".2e")
r.line("rho=0, N=400000, twelve other seeds, z=(MC-0.81)/se:")
z0 = []
for sd in range(201, 213):
    p, se = m.biv_box_mc(0.0, -z, z, N, sd)
    z0.append((p - single ** 2) / se)
r.line("  " + " ".join(f"{v:5.2f}" for v in z0[:6]))
r.line("  " + " ".join(f"{v:5.2f}" for v in z0[6:]))
m0 = sum(z0) / len(z0)
r.kv("  mean z", m0, ".3f")
r.kv("  spread of z", math.sqrt(sum((v - m0) ** 2 for v in z0) / (len(z0) - 1)), ".3f")
r.line()
r.line("opposite-direction pair P(X<=z and Y>=-z), each constraint at 0.95:")
for rho in (-0.5, 0.0, 0.5, 0.8, 0.95):
    r.line(f"  rho={rho:5.2f}: {m.biv_opposite(rho, z):.5f}")
r.line()
r.line("k independent dimensions, each accommodating 0.90:")
for k in (1, 2, 3, 5, 8, 10):
    r.line(f"  k={k:2d}: {single ** k:.4f}")
r.line("k needed so that the joint figure drops below one half:")
r.kv("  k", math.ceil(math.log(0.5) / math.log(single)))
r.line()
r.line("per-dimension coverage needed for 0.90 joint when independent:")
for k in (2, 3, 5):
    q = 0.90 ** (1 / k)
    zz = m.ND.inv_cdf(0.5 + q / 2)
    r.line(f"  k={k}: each {q:.4f} -> two-sided z = {zz:.3f}")
c.publish(joint_single=single)
r.save(c.out("l_joint"))
