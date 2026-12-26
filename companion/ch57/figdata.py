r"""Curves of the Chapter 57 figures and the few numbers of the text that no lesson program prints.
Output: diagrams/data/ch57-*.csv, companion/ch57/expected/extras.txt.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT, Report, write_csv

D = "diagrams/data/ch57-"
mu = c.mu_total("lead")
r = Report()
r.line("Numbers of the text outside the lesson programs")

# ---- transmission line by line
kept, _ = c.weights("I-131")
low = [(E, w) for E, w in kept if E < 0.45]
high = [(E, w) for E, w in kept if E >= 0.45]
T = m.required_T(c.P_T, c.BATCH_GBQ["I-131"] * 1000, c.GK("I-131"), c.D_OP)
lg = lambda v: f"{max(math.log10(max(v, 1e-30)), -6):.4f}"
write_csv(D + "wall.csv", ["mm", "low", "high", "all"],
          [[x, lg(m.transmission(low, mu, x / 10)), lg(m.transmission(high, mu, x / 10)), lg(m.transmission(kept, mu, x / 10))] for x in range(0, 46)])
r.kv("share of lines below 0.45 MeV and above", f"{sum(w for _, w in low):.4f}, {sum(w for _, w in high):.4f}")
x0 = m.thickness_for(T, kept, mu)
r.kv("behind the wall, share of the lines above 0.45 MeV", 100 * m.transmission(high, mu, x0) / T, ".1f", "%")
for x in (0, 1, 2, 3):
    r.kv(f"lead {10 * x} mm: low group, high group", f"{m.transmission(low, mu, x):.3e}, {m.transmission(high, mu, x):.3e}")

# ---- thickness against activity
rows = []
for i in range(0, 81):
    A = 10 ** (-1 + i / 20)
    rows.append([f"{math.log10(A):.3f}"] + [f"{10 * m.thickness_for(m.required_T(c.P_T, A * 1000, c.GK(n), c.D_OP), c.weights(n)[0], mu):.3f}" for n in ("F-18", "Lu-177", "I-131")])
write_csv(D + "kinds.csv", ["lgA", "f", "lu", "i"], rows)

# ---- the shell at the wall of the puzzle
W, De, H = c.BOX["inner_W_m"], c.BOX["inner_D_m"], c.BOX["inner_H_m"]
x = c.PUZ["wall_mm"] / 10
M = m.shell_mass_kg(W, De, H, x, c.RHO["lead"])
foot = (W + 2 * x / 100) * (De + 2 * x / 100)
r.line()
r.kv("shell of 35 mm lead: mass", M, ".0f", "kg")
r.kv("   load over the whole foot, over the ring", f"{M * 9.80665 / foot / 1000:.1f}, {M * 9.80665 / (foot - W * De) / 1000:.0f}", "", "kPa")

# ---- line of stations
write_csv(D + "line.csv", ["min", "f"], [[t, f"{100 * m.decay_fraction(t, c.T12('F-18')):.3f}"] for t in range(0, 81)])

# ---- glass
Dy = m.kerma_rate(c.BATCH_GBQ["I-131"] * 1000, c.GK("I-131"), c.BRN["dose_distance_m"]) * 1e-6 * c.BRN["hours_per_week"] * c.BRN["weeks_per_year"]
write_csv(D + "brown.csv", ["a", "one", "ten"], [[y, f"{100 * math.exp(-c.BRN['kappa_per_Gy'] * Dy * y):.3f}", f"{100 * math.exp(-c.BRN['kappa_per_Gy'] * 10 * Dy * y):.3f}"] for y in range(0, 51)])

# ---- gloves: expected failures per year of the set
G = c.GLV
lam = G["failure_per_glove_per_month"]
eta = m.weibull_eta_from_mean(1 / lam, G["weibull_shape"])
write_csv(D + "glove.csv", ["mo", "const", "wear"],
          [[t, f"{12 * G['n_gloves'] * lam:.4f}", f"{12 * G['n_gloves'] * m.age_replacement_rate(t, eta, G['weibull_shape'], 800):.4f}"] for t in range(1, 49)])

# ---- pressure decay and one tenth of a kelvin
CA = c.CAIR
C = m.leak_coeff(CA["leak_pct_per_h_at_test"], CA["V_m3"], CA["test_dp_Pa"], c.N_LEAK)
kap = c.P_ATM * C / CA["V_m3"]
n = c.N_LEAK
p = lambda t: (max(0.0, CA["test_dp_Pa"] ** (1 - n) - (1 - n) * kap * t)) ** (1 / (1 - n))
dT = lambda K: c.P_ATM * K / 293.15
write_csv(D + "leak.csv", ["min", "leak", "warm", "cool"],
          [[f"{t / 60:.2f}", f"{p(t):.3f}", f"{p(t) + dT(0.1) * t / 600:.3f}", f"{p(t) - dT(0.1) * t / 600:.3f}"] for t in range(0, 601, 10)])
r.line()
r.kv("pressure of 1 K at constant volume", dT(1.0), ".1f", "Pa")
r.kv("temperature change that fakes the whole 50 Pa", 50 / dT(1.0), ".3f", "K")
r.kv("true leak, pressure after 600 s", p(600), ".1f", "Pa")
r.kv("same, 0.1 K warmer / cooler", f"{p(600) + dT(0.1):.1f}, {p(600) - dT(0.1):.1f}", "", "Pa")
q100 = CA["leak_pct_per_h_at_test"] / 100 * CA["V_m3"] * 1000
r.kv("leak at 100 Pa", q100, ".2f", "L/h")
r.kv("air to lose for 50 Pa", 50 / c.P_ATM * CA["V_m3"] * 1000, ".3f", "L")
p_lab = c.ho(51, "network.p_lab_Pa")
r.kv("cell and laboratory, against outside", f"{c.P_CELL_PA:.2f}, {p_lab:.2f}", "", "Pa")
r.kv("inflow if the leaks open to the laboratory", m.leak_flow(C, c.P_CELL_PA - p_lab, n) * 3.6e6, ".2f", "L/h")
r.kv("Chapter 39 hall leak of 3 % per day, per hour", 3 / 24, ".3f", "%/h")

# ---- exhaust: temperature rise against flow
S = c.SVC
write_csv(D + "air.csv", ["q", "dT"], [[q, f"{S['electric_W'] / (S['rho_air'] * S['cp_air_J_kgK'] * q / 3600):.3f}"] for q in range(30, 301, 5)])

# ---- the bed week by week (activity put in once a week)
A1 = c.FLT["airborne_per_batch"] * c.BATCH_GBQ["I-131"] * 1000
L = c.LAM("I-131") * 86400
rows, a = [], 0.0
for w in range(0, 13):
    a += A1
    rows.append([7 * w, f"{a:.3f}"])
    for d in range(1, 8):
        rows.append([7 * w + d, f"{a * math.exp(-L * d):.3f}"])
    a *= math.exp(-L * 7)
write_csv(D + "bed.csv", ["d", "A"], rows)
r.line()
r.kv("iodine to the bed per week", A1, ".2f", "MBq")
r.kv("peak and trough of the sawtooth", f"{A1 / (1 - math.exp(-7 * L)):.1f}, {A1 / (1 - math.exp(-7 * L)) - A1:.1f}", "", "MBq")
r.kv("share of the plateau after 4 weeks (constant feed)", 100 * (1 - math.exp(-28 * L)), ".1f", "%")
r.kv("bed DF with the bypass: share captured", 100 * (1 - 1 / c.ho(51, "iodine.DF_bed_with_bypass")), ".2f", "%")

# ---- waiting before opening
A = c.ACC
rows = []
for i in range(0, 121):
    h = 10 ** (i / 30)
    rows.append([f"{i / 30:.4f}"] + [lg(m.kerma_rate(A["residual_GBq"] * 1000, c.GK(q), A["distance_m"]) * 0.5 ** (h / (c.T12(q) / 3600))) for q in ("F-18", "Cu-64", "Lu-177", "I-131")])
write_csv(D + "wait.csv", ["lgh", "f", "cu", "lu", "i"], rows)

# ---- availability
R = c.REL
Ap = m.series_availability([m.avail(f, t) for f, t in zip(R["mtbf_h"], R["mttr_h"])])
r.line()
r.kv("availability, product", Ap, ".5f")
r.kv("availability, parts wait while the cell stands", 1 / (1 + sum(t / f for f, t in zip(R["mtbf_h"], R["mttr_h"]))), ".5f")

# ---- capacity and waiting against load
K = c.CAP
occ = [a_ + b for a_, b in zip(K["occupancy_h"], K["turnaround_h"])]
load = sum(b * h for b, h in zip(K["batches_per_week"], occ))
ES = m.mean_service(K["batches_per_week"], occ)
U = K["week_hours"] * Ap * K["util_max"]
r.kv("load at which one cell is full, two, three", f"{U:.1f}, {2 * U:.1f}, {3 * U:.1f}", "", "cell-h/week")


def Wq(k, Lw):
    a = Lw / K["week_hours"] / Ap
    return m.erlang_c(k, a) / (k / ES - a / ES) if a < k else float("inf")


rows = []
for i in range(2, 76):
    rows.append([i] + [f"{min(Wq(k, i), 99):.4f}" for k in (1, 2, 3)])
write_csv(D + "queue.csv", ["load", "one", "two", "three"], rows)
half = c.T12("F-18") / 3600


def load_at(k, w):
    lo, hi = 0.1, k * 40 * Ap - 1e-6
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if Wq(k, mid) < w else (lo, mid)
    return (lo + hi) / 2


r.kv("mean wait at the load of the lesson, 2 and 3 cells", f"{Wq(2, load):.2f}, {Wq(3, load):.2f}", "", "h")
r.kv("F-18 left after the mean wait, 2 and 3 cells", f"{0.5 ** (Wq(2, load) / half):.3f}, {0.5 ** (Wq(3, load) / half):.3f}")
r.kv("mean wait at the ceiling load, 1, 2, 3 cells", ", ".join(f"{Wq(k, k * U):.1f}" for k in (1, 2, 3)), "", "h")
r.kv("load for a mean wait of 0.5 h, 1, 2, 3 cells", ", ".join(f"{load_at(k, 0.5):.1f}" for k in (1, 2, 3)), "", "cell-h/week")
r.kv("load for a mean wait of 1 h, 1, 2, 3 cells", ", ".join(f"{load_at(k, 1.0):.1f}" for k in (1, 2, 3)), "", "cell-h/week")
r.kv("F-18 left after 0.5 h", 0.5 ** (0.5 / half), ".3f")
# one input of the capacity rule at a time
r.line("cells when the load is multiplied by 0.5, 0.75, 0.9, 1.1, 1.25, 1.5")
r.kv("load", ", ".join(str(math.ceil(load * f / U)) for f in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5)))

# ---- puzzle with scatter
with open(os.path.join(ROOT, "companion", "ch57", "expected", "hole_mc.json"), encoding="utf-8") as fh:
    J = json.load(fh)
r.line()
for lab in ("hole", "wall"):
    for k in ("front", "desk"):
        q = J[lab][k]
        r.kv(f"{lab}, {k}: straight, scattered, sum", f"{q['direct']:.2f}, {q['scattered']:.2f}, {q['direct'] + q['scattered']:.2f}", "", "uGy/h")
h = J["hole"]
r.kv("desk / front with scatter", (h["desk"]["direct"] + h["desk"]["scattered"]) / (h["front"]["direct"] + h["front"]["scattered"]), ".1f")
if __name__ == "__main__":
    r.save(c.out("extras"))
