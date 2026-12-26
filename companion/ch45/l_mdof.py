"""Lessons f-mdof, f-modal: the two-storey building by hand-sized numbers, the three-storey one by program."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
b2 = c.R("bldg2")
M2, K2 = m.shear_matrices(b2["m_kg"], b2["k_N_m"])
w2, ph2 = m.modes(M2, K2)
r.line("two storeys: m = 1.0e5 kg each, story stiffness 1.0e8 N/m each")
r.line("K =" + str(K2.tolist()))
r.kv("closed form w1^2 = (k/m)(3 - sqrt5)/2", 1000 * (3 - math.sqrt(5)) / 2, ".4f", "rad2/s2")
r.kv("closed form w2^2 = (k/m)(3 + sqrt5)/2", 1000 * (3 + math.sqrt(5)) / 2, ".4f", "rad2/s2")
r.kv("eigen solver w1^2", w2[0] ** 2, ".4f")
r.kv("eigen solver w2^2", w2[1] ** 2, ".4f")
r.kv("f1", w2[0] / 2 / math.pi, ".4f", "Hz")
r.kv("f2", w2[1] / 2 / math.pi, ".4f", "Hz")
r.kv("w2 / w1", w2[1] / w2[0], ".4f")
r.line("mass-normalised shapes (columns), top positive:")
r.line(f"  mode1  {ph2[0,0]*1000:8.4f} {ph2[1,0]*1000:8.4f}  (x1e-3)")
r.line(f"  mode2  {ph2[0,1]*1000:8.4f} {ph2[1,1]*1000:8.4f}  (x1e-3)")
r.kv("ratio phi_11/phi_21 (golden)", ph2[0, 0] / ph2[1, 0], ".5f")
r.kv("ratio phi_12/phi_22", ph2[0, 1] / ph2[1, 1], ".5f")
r.kv("orthogonality phi1^T M phi2", float(ph2[:, 0] @ M2 @ ph2[:, 1]), ".2e")
r.kv("orthogonality phi1^T K phi2", float(ph2[:, 0] @ K2 @ ph2[:, 1]), ".2e")
r.kv("phi1^T K phi1 / w1^2", float(ph2[:, 0] @ K2 @ ph2[:, 0]) / w2[0] ** 2, ".6f")
G2, me2 = m.participation(M2, ph2)
r.kv("Gamma_1", G2[0], ".4f")
r.kv("Gamma_2", G2[1], ".4f")
r.kv("effective mass fraction, mode 1", me2[0] / 2e5, ".4f")
r.kv("effective mass fraction, mode 2", me2[1] / 2e5, ".4f")
r.line()
b3 = c.R("bldg3")
M3, K3 = c.bldg3()
w3, ph3 = m.modes(M3, K3)
G3, me3 = m.participation(M3, ph3)
tot = float(np.sum(np.diag(M3)))
r.line("three storeys: m = 2.0e5 2.0e5 1.5e5 kg, k = 4.0e8 3.2e8 2.4e8 N/m")
r.line("mode     f Hz   T s    Gamma     eff.mass frac   cumulative")
cum = 0.0
for i in range(3):
    cum += me3[i] / tot
    r.line(f"{i+1:4d} {w3[i]/2/math.pi:9.4f} {2*math.pi/w3[i]:7.4f} {G3[i]:9.3f} {me3[i]/tot:12.4f} {cum:12.4f}")
r.line("shapes, normalised to top = 1:")
for i in range(3):
    s = ph3[:, i] / ph3[2, i]
    r.line(f"  mode {i+1}: {s[0]:8.4f} {s[1]:8.4f} {s[2]:8.4f}")
r.kv("omega_1", w3[0], ".6f", "rad/s")
r.kv("sum of phi_ji Gamma_i, floor 1", float(sum(ph3[0, i] * G3[i] for i in range(3))), ".6f")
r.kv("sum of phi_ji Gamma_i, floor 3", float(sum(ph3[2, i] * G3[i] for i in range(3))), ".6f")
r.line()
# static check by flexibility: Rayleigh quotient with a straight-line shape
x = np.array([1.0, 2.0, 3.0])
rq = float(x @ K3 @ x / (x @ M3 @ x))
r.kv("Rayleigh quotient, shape 1-2-3", math.sqrt(rq), ".4f", "rad/s")
r.kv("exact w1", w3[0], ".4f", "rad/s")
r.kv("relative error of the quotient", (math.sqrt(rq) - w3[0]) / w3[0], "+.4f")
r.save(c.out("l_mdof"))
c.publish(mdof2_f1=w2[0] / 2 / math.pi, mdof2_f2=w2[1] / 2 / math.pi, mdof2_w1sq=w2[0] ** 2, mdof2_w2sq=w2[1] ** 2,
          mdof2_closed_w1sq=1000 * (3 - math.sqrt(5)) / 2, mdof3_f1=w3[0] / 2 / math.pi, mdof3_f2=w3[1] / 2 / math.pi,
          mdof3_f3=w3[2] / 2 / math.pi, mdof3_meff1=me3[0] / tot, mdof3_rq_err=(math.sqrt(rq) - w3[0]) / w3[0],
          mdof2_gam1=G2[0], mdof2_gam2=G2[1], mdof3_gam1=G3[0])
