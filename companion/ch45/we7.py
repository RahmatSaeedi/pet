"""WE 45-7: the published two-storey frame under El Centro, by hand from the printed spectral displacements."""
import math

import common as c
from homayoun.report import Report

P = c.R("published_elcentro")
r = Report()
k, sd = P["k_N_m"][1], (0.153, 0.06445)
r.line("2 L^2 - 5 L + 2 = 0:  L = 0.5, 2;  w = sqrt(L k / m)")
top, V = [], []
for L, g, s in ((0.5, 4 / 3, sd[0]), (2.0, -1 / 3, sd[1])):
    w, ph = math.sqrt(L * k / 2500.0), 1 - L
    top.append(g * s)
    V.append(2 * k * ph * g * s / 1e3)
    r.line(f" w {w:7.3f} T {2 * math.pi / w:.3f} s phi1 {ph:+.1f} Gamma {g:+.4f}  top {top[-1]:+.4f} m  V {V[-1]:+.2f} kN")
r.line(f"root of sum of squares: top {math.hypot(*top):.4f} m  V {math.hypot(*V):.2f} kN")
r.line(f"printed, step by step:  top {P['u_top_m']} m  V {P['V_kN']} kN")
r.save(c.out("we7"))
