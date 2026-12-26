"""Lesson i-slab: beam on a Winkler foundation: closed form, finite differences,
bending stress under the wheel and sensitivity to k and h."""
import math

import common as c
import model as m
from homayoun.report import Report

P = c.R("pavement")
V = c.V()
wheel = V["wheel_kN"]
h, E, kb = P["slab_h_m"], P["E_slab_kPa"], P["k_sub_kN_m3"] * P["beam_b_m"]
b = P["beam_b_m"]
EI = E * b * h ** 3 / 12.0
beta, w0, M0 = m.beam_on_winkler(wheel, EI, kb)
r = Report()
r.kv("slab thickness", h, ".3f", "m")
r.kv("E (teaching)", E / 1e6, ".1f", "GPa")
r.kv("subgrade modulus k (teaching)", P["k_sub_kN_m3"], ".0f", "kN/m3")
r.kv("EI per metre width", EI, ".2f", "kN m2")
r.kv("beta = (k b / 4EI)^(1/4)", beta, ".5f", "1/m")
r.kv("characteristic length 1/beta", 1.0 / beta, ".4f", "m")
r.kv("wheel load P", wheel, ".3f", "kN")
r.kv("deflection w0 = P beta / (2 k b)", 1000 * w0, ".4f", "mm")
r.kv("moment M0 = P / (4 beta)", M0, ".4f", "kN m")
sig = 6.0 * M0 / (b * h * h)
r.kv("bending stress 6 M / (b h^2)", sig, ".1f", "kPa")
r.kv("pressure on the subgrade k w0", P["k_sub_kN_m3"] * w0, ".3f", "kPa")
# the reactions of all springs must add up to the wheel load (not used to build C)
from scipy import integrate
wx = lambda x: w0 * math.exp(-beta * x) * (math.cos(beta * x) + math.sin(beta * x))
load_back = 2.0 * kb * integrate.quad(wx, 0.0, 40.0 / beta, epsabs=1e-13, epsrel=1e-12)[0]
r.kv("sum of spring reactions 2 k b int w dx", load_back, ".4f", "kN")
r.line()
r.line("finite differences against the closed form (beam length 16/beta)")
r.line("   nodes    w mm        M kN m      dw %      dM %")
fd = {}
for nx in (501, 1001, 2001, 4001):
    wf, Mf = m.beam_fd(wheel, EI, kb, 8.0 / beta, nx)
    fd[nx] = (wf, Mf)
    r.line(f"  {nx:6d}  {1000 * wf:9.5f}  {Mf:10.4f}  {100 * (wf / w0 - 1):8.4f}  {100 * (Mf / M0 - 1):8.4f}")
r.line()
r.line("sensitivity of the bending stress")
r.line("  case            beta      M kN m   stress kPa   ratio to base")
base = sig
rows = {}
for nm, kk, hh in (("k x 0.5", 0.5, 1.0), ("k x 2", 2.0, 1.0), ("k x 10", 10.0, 1.0), ("h x 0.8", 1.0, 0.8), ("h x 1.2", 1.0, 1.2)):
    EI2 = E * b * (hh * h) ** 3 / 12.0
    kb2 = kb * kk
    be, ww, MM = m.beam_on_winkler(wheel, EI2, kb2)
    ss = 6 * MM / (b * (hh * h) ** 2)
    rows[nm] = (be, MM, ss, ss / base)
    r.line(f"  {nm:<12}  {be:7.4f}  {MM:8.4f}  {ss:10.1f}   {ss / base:8.4f}")
r.kv("exponent check: ratio for k x 2 against 2^(-1/4)", rows["k x 2"][3], ".5f")
r.kv("2^(-1/4)", 2 ** -0.25, ".5f")
r.kv("exponent check: h x 1.2 against 1.2^(-5/4)", rows["h x 1.2"][3], ".5f")
r.kv("1.2^(-5/4)", 1.2 ** -1.25, ".5f")
r.save(c.out("l_i_slab"))
c.publish(slab_load_back=load_back, beta_slab=beta, w0_slab=w0, M0_slab=M0, sigma_slab=sig, fd_w4001=fd[4001][0], fd_M4001=fd[4001][1], fd_w501=fd[501][0], fd_M501=fd[501][1],
          EI_slab=EI, k_x2_ratio=rows["k x 2"][3], k_x10_ratio=rows["k x 10"][3], h_x12_ratio=rows["h x 1.2"][3], p_sub=P["k_sub_kN_m3"] * w0)
