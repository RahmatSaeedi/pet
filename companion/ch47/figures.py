"""Figure data for Chapter 47 (diagrams/data/ch47-*.csv). No LaTeX here."""
import json
import math
import os

import common as c
import model as m

D = os.path.join(c.ROOT, "diagrams", "data")
os.makedirs(D, exist_ok=True)
V = c.V()


def save(name, header, rows):
    with open(os.path.join(D, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(",".join(header) + "\n")
        for r in rows:
            fh.write(",".join(format(x, ".6g") for x in r) + "\n")


# upper-bound factors against the number of rays/blocks, with the exact Nq line
rows = [(n, V["Nq30_ub%d" % n], V["Nq30"]) for n in (1, 2, 4, 8, 16)]
save("ch47-ubound.csv", ["n", "ub", "exact"], rows)
rows = [(n, V["Ng30_fr%d" % n]) for n in (1, 2, 4, 8)]
save("ch47-ubound-g.csv", ["n", "ub"], rows)

# degree of consolidation against the time factor
rows = []
for k in range(0, 101):
    tv = 0.015 * k
    rows.append((tv, 100.0 * (m.u_avg_series(tv) if tv > 0 else 0.0), 100.0 * math.sqrt(4.0 * tv / math.pi) if tv < 0.2827 else 100.0 * m.u_avg_series(tv)))
save("ch47-uavg.csv", ["Tv", "U", "Usqrt"], rows)

# peak runoff against storm duration for the time-area picture
RF = c.R("rainfall")
Cw, A = V["C_weighted"], V["A_site_ha"]
tc = V["tc_site"]
rows = []
for k in range(1, 121):
    d = 0.25 * k
    i = m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], d)
    rows.append((d, i, Cw * i * A * min(d / tc, 1.0) / 360.0))
save("ch47-peak.csv", ["d", "i", "Q"], rows)
# lesson pictures
L, S, F = c.R("soil_layers"), c.R("settlement"), c.R("footing")
rows = []
for z in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0):
    a = m.stress_profile(L, z, 2.0)
    b = m.stress_profile(L, z, 0.0)
    rows.append((z, a[0], a[1], a[2], b[2]))
save("ch47-profile.csv", ["z", "tot", "u", "eff", "eff0"], rows)
rows = [(z, m.rect_center(1.0, 20.0, 30.0, z), m.strip_center(1.0, 2.0, z)) for z in [0.1] + [0.5 * k for k in range(1, 41)]]
save("ch47-spread.csv", ["z", "raft", "strip"], rows)
Stot = 1000.0 * V["Sc_n12"]
rows = [(0.0, 0.0)]
for k in range(1, 81):
    t = 10.0 * (k / 80.0) ** 2
    rows.append((t, Stot * m.u_avg_series(S["cv_m2_per_yr"] * t / 9.0)))
save("ch47-settle.csv", ["t", "s"], rows)
D9 = 0.9
Qf = m.manning_full_Q(D9, 0.013, 0.005)
Vf = Qf / (math.pi * D9 ** 2 / 4)
rows = []
for k in range(1, 101):
    y = 0.01 * k
    th = 2.0 * math.acos(1.0 - 2.0 * y)
    ar = (th - math.sin(th)) / (2.0 * math.pi)
    rh = (th - math.sin(th)) / th
    rows.append((y, ar * rh ** (2.0 / 3.0), rh ** (2.0 / 3.0)))
save("ch47-partfull.csv", ["y", "q", "v"], rows)
PV = V["wheel_kN"] / V["A_contact"]
rows = [(0.02 * k, m.circle_center(PV, V["a_wheel"], 0.02 * k)) for k in range(2, 61)]
save("ch47-wheel.csv", ["z", "s"], rows)
b = V["beta_slab"]
rows = []
for k in range(-100, 101):
    x = 0.05 * k
    y = b * abs(x)
    rows.append((x, 1000 * V["w0_slab"] * math.exp(-y) * (math.cos(y) + math.sin(y)), V["M0_slab"] * math.exp(-y) * (math.cos(y) - math.sin(y))))
save("ch47-slab.csv", ["x", "w", "M"], rows)
print("figures: csv written")
