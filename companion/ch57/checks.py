r"""Chapter 57 checks: every verification quoted in the lessons, each with what DIFFERS between the
two routes.  Writes expected/checks.txt and expected/checks.json (unrounded values, read by gen_tables
and handover).  Raw strings only."""
import json
import math
import os
import random

import common as c
import model as m
from homayoun.report import Report, ROOT

V = {}
rows = []                 # (key, what, route A, route B, differs, independence, value)


def add(key, what, a, b, differs, indep, val):
    rows.append((key, what, a, b, differs, indep, val))
    V[key] = val


d, P = c.D_OP, c.P_T
muPb = c.mu_total("lead")

# 1. thickness: solved wall against the transmission it was solved for
n = "I-131"
kept, _ = c.weights(n)
T = m.required_T(P, c.BATCH_GBQ[n] * 1000.0, c.GK(n), d)
x = m.thickness_for(T, kept, muPb)
add("wall_residual", "transmission at the solved thickness", "bisection for x", "transmission(x) minus the target",
    "nothing: the second route evaluates the first route's answer", "re-run", m.transmission(kept, muPb, x) / T - 1.0)

# 2. kerma at 1 m for Lu-177 against Chapter 32's own printed peak (per product, dedicated cell)
K1 = m.kerma_rate(c.BATCH_GBQ["Lu-177"] * 1000.0, c.GK("Lu-177"), 1.0)
Ch32 = c.printed_after("companion/ch32/expected/l_i_hotcell.txt", "peak per product", "Lu-177", 1) * 1e6
add("kerma_1m", "Lu-177 kerma at 1 m", "A gammaK / d^2 with gammaK from the hand-over",
    "Chapter 32's printed dedicated-cell peak (Gy/h)", "same product of A and gammaK read from the table: Chapter 32 prints it, this chapter recomputes it",
    "consistency", K1 / Ch32 - 1.0)

# 3. mu of lead at 511 keV: Chapter 33's element-sum table against Chapter 34's mass-coefficient reading
mu33 = float(c.MED["lead"].mu(0.511, "total_with_coh"))
mu34 = c.ho(34, "atten.mu_Pb_511keV_total")
add("mu_pb_511", "mu of lead at 511 keV, both TOTAL", "Chapter 33: element sum of XCOM partials on a 400-point grid",
    "Chapter 34: tabulated mass coefficient times density, log-log", "different file, interpolation and grid; both files are NIST compilations on nearly the same cross sections",
    "not independent", mu33 / mu34 - 1.0)

# 4. pressure decay: closed form against Runge-Kutta
CA = c.CAIR
Cc = m.leak_coeff(CA["leak_pct_per_h_at_test"], CA["V_m3"], CA["test_dp_Pa"], c.N_LEAK)
kap = c.P_ATM * Cc / CA["V_m3"]
tcf = m.decay_time_to(CA["test_dp_Pa"], CA["test_dp_Pa"] / 2, kap, c.N_LEAK)
trk = m.decay_time_rk4(CA["test_dp_Pa"], CA["test_dp_Pa"] / 2, kap, c.N_LEAK, 0.05)
add("decay", "time for 100 Pa to fall to 50 Pa", "closed form of d dp/dt = -kappa dp^n", "Runge-Kutta 4, step 0.05 s",
    "numerical integration in place of the closed solution", "same model, exact vs numerical", trk - tcf)
V["decay_cf"] = tcf

# 5. disc against point: the point value is the first term of the expansion of ln(1+x)/x
Rr = m.disc_radius(c.DEC["area_m2"])
xx = (Rr / c.DEC["distance_m"]) ** 2
add("disc", "kerma of the wiped surface at 1 m", "uniform disc on axis: ln(1+x)/x", "point stand-in: first term, 1",
    "the point route drops the terms -x/2 + x^2/3 - ...", "same model, exact vs expanded", 1.0 / m.disc_over_point(Rr, c.DEC["distance_m"]) - 1.0)
V["disc_x"] = xx

# 6. window glass: all lines against one energy
kl, _ = c.weights("I-131")
T_ = m.required_T(P, c.BATCH_GBQ["I-131"] * 1000.0, c.GK("I-131"), d)
xp = m.thickness_for(T_, kl, muPb)
xg = m.thickness_for(T_, kl, c.mu_total("lead_glass"))
E1 = max(kl, key=lambda t: t[1])[0]
x1 = m.glass_for_equivalent(xp, muPb(E1), c.mu_total("lead_glass")(E1))
add("glass_one_energy", "glass thickness for the I-131 wall", "every kept line, glass mu from Chapter 33",
    "lead thickness times mu_Pb/mu_glass at the strongest line", "the second route drops all lines but one",
    "same model, exact vs truncated", x1 / xg - 1.0)

# 7. Erlang C against a simulation (n and the standard error are printed)
CP = c.CAP
occ = [o + t for o, t in zip(CP["occupancy_h"], CP["turnaround_h"])]
ES = m.mean_service(CP["batches_per_week"], occ)
lam = sum(CP["batches_per_week"]) / CP["week_hours"]
cc = 2
Wq_cf = m.erlang_c(cc, lam * ES) / (cc / ES - lam)
rng = random.Random(570)
N = 400000
t_arr, free = 0.0, [0.0] * cc
waits = []
for i in range(N):
    t_arr += rng.expovariate(lam)
    j = min(range(cc), key=lambda q: free[q])
    start = max(t_arr, free[j])
    waits.append(start - t_arr)
    free[j] = start + rng.expovariate(1.0 / ES)
w = waits[1000:]
mean = sum(w) / len(w)
nb = 200                                          # batch means: honest error for a correlated series
bl = len(w) // nb
bm = [sum(w[i * bl:(i + 1) * bl]) / bl for i in range(nb)]
se = math.sqrt(sum((q - mean) ** 2 for q in bm) / (nb - 1) / nb)
add("erlang", "mean wait of two cells", "Erlang C closed form", "event simulation, exponential service",
    "random sampling of the same queue in place of the formula", "same model, exact vs numerical", mean / Wq_cf - 1.0)
V["erlang_mean"], V["erlang_cf"], V["erlang_se_rel"], V["erlang_n"] = mean, Wq_cf, se / Wq_cf, N

# 7b. two Monte Carlo programs on one slab: Chapter 33's point_through (normal line) and hole_mc.py (delta tracking, slant line)
import wall_scatter as WS
with open(os.path.join(ROOT, "companion", "ch57", "expected", "hole_mc.json"), encoding="utf-8") as fh:
    HM = json.load(fh)["wall"]["front"]
B_hole = (HM["direct"] + HM["scattered"]) / HM["direct"]
import puzzle as PZ
L_s = 1000 * PZ.lead_path(PZ.P0, PZ.P0["o"], PZ.P0["zf"], False)
kI, _ = c.weights("I-131")
B_wall = WS.T_scatter(kI, L_s) / sum(w * math.exp(-WS.mu0(E) * L_s / 10) for E, w in kI)
add("mc_pair", "buildup of all I-131 lines behind the wall of the puzzle", "hole_mc.py, person at a slant", "wall_mc.py, same lead path, perpendicular",
    "another program and another geometry; same cross sections", "same model, exact vs numerical", B_wall / B_hole - 1.0)
V["B_hole"], V["B_wall"] = B_hole, B_wall

# 8. M/M/1 identity of the Erlang code
add("mm1", "Erlang C at one cell", "erlang_c(1, a)", "the M/M/1 result P(wait) = rho",
    "none: the c-server code contains the single server as a case", "consistency", m.erlang_c(1, 0.6) / 0.6 - 1.0)

UNITS = {"wall_residual": "relative", "kerma_1m": "relative", "mu_pb_511": "relative", "decay": "s",
         "disc": "relative", "glass_one_energy": "relative", "erlang": "relative", "mm1": "relative", "mc_pair": "relative"}
rep = Report()
rep.line("Chapter 57 checks: what each pair of routes differs by")
for key, what, a, b, differs, indep, val in rows:
    rep.line(f"{key}: {val:+.3e} {UNITS[key]}  [{indep}]")
rep.line(f"erlang simulation: n = {N}, rel. s.e. {V['erlang_se_rel']:.2e} (batch means)")
if __name__ == "__main__":
    rep.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch57", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"values": V, "units": UNITS, "rows": [list(q[:6]) + [q[6]] for q in rows]}, fh, indent=1, ensure_ascii=False)
