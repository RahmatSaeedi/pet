r"""Chapter 68 validation rows.  Each row: two routes, what DIFFERS (one thing), one of four labels
(independent, consistency, rerun, same = same model with one route exact and the other an approximation of it),
the disagreement.  The three independent rows compare with a published CALCULATION (NUREG/CR-3474); no row
compares this chapter with a measurement on a real reactor.
Written to expected/checks.json and checks.txt."""
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp

import common as c
import inventory as inv
import l_cut
import l_fuel
import model as m
import plan

rows = []


def add(key, r1, r2, label, diff, unit="rel"):
    rows.append(dict(key=key, r1=float(r1), r2=float(r2), label=label, diff=float(diff), unit=unit, se=None, n=None))


# 1. K-cycle series: closed geometric sum against stepping cycle by cycle (the same series, two loops)
worst = 0.0
for n in ("Mn-54", "Fe-55", "Co-60", "H-3", "Ni-63", "C-14"):
    lam = c.lam_s(n)
    a = m.cycles_growth(1e-10, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
    b = m.cycles_growth_loop(1e-10, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
    worst = max(worst, abs(a / b - 1.0))
add("cycles.loop", 1.0, 1.0 + worst, "rerun", worst)

# 1b. cobalt-60 of the grid with the target used up: closed sum against direct integration of the two equations,
# cycle by cycle, by a general solver
u_ = c.M25.rate_capture(c.SIG_CO, c.I0_CO, 1.0, {"phi_th": inv.pos_of("reflbox")["phi_th"], "f": inv.pos_of("reflbox")["f"]})
lam = c.lam_s("Co-60")
y_ = [1.0, 0.0]
for _k in range(inv.K_CYCLES):
    if _k:
        y_[1] *= math.exp(-lam * inv.TOFF_S)
    y_ = list(solve_ivp(lambda t, y: [-u_ * y[0], u_ * y[0] - lam * y[1]], [0, inv.TC_S], y_, rtol=1e-9, atol=1e-16).y[:, -1])
cl_ = m.cycles_growth_used(u_, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES, u_)
add("cobalt.used", cl_, y_[1], "same", y_[1] / cl_ - 1.0)

# 2. exact cycle series against the duty-average approximation (Co-60 and Fe-55 worst-case over the six)
lam = c.lam_s("Mn-54")
ex = m.cycles_growth(1e-10, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
du = m.duty_growth(1e-10, lam, inv.DUTY_EXACT, inv.LIFE_S)
add("cycles.duty", ex, du, "same", du / ex - 1.0)

# 3. Chapter 59's duty-average concrete activation against this chapter's exact series for the same Co trace
f_face = inv.concrete_face(plan.CON["base_gap_cm"], plan.CON["kappa_th_over_fast"])
n_co = c.M59.atoms_per_g(c.TRC["co_ordinary"], inv.AWT["Co"])
p = m.rate_per_atom(c.SIG_CO, f_face["phi_th"]) * (1.0 + c.I0_CO / (c.SIG_CO * float(c.EU["f_epi_grid"][1])))
lam_co = c.lam_s("Co-60")
a_cyc = n_co * m.activity(m.cycles_growth(p, lam_co, inv.TC_S, inv.TOFF_S, inv.K_CYCLES), lam_co)
add("concrete.ch59", f_face["Co-60"], a_cyc, "same", a_cyc / f_face["Co-60"] - 1.0)

# 4. Ni-59: closed form against numerical integration of the same two equations
phi = inv.pos_of("grid")["phi_th"]
lam59 = c.lam_s("Ni-59")
p58 = m.rate_per_atom(inv.NI["Ni58_g"], phi) * inv.DUTY_EXACT
burn = m.rate_per_atom(inv.NI["Ni59_g"] + inv.NI["Ni59_a"] + inv.NI["Ni59_p"], phi) * inv.DUTY_EXACT
closed = m.two_step_ni59(1.0, p58, lam59, burn, inv.LIFE_S)
sol = solve_ivp(lambda t, y: [p58 - (lam59 + burn) * y[0]], [0, inv.LIFE_S], [0.0], rtol=1e-11, atol=1e-30)
add("ni59.ode", closed, sol.y[0][-1], "same", sol.y[0][-1] / closed - 1.0)

# 5. Ni-59: Ni-58 depletion neglected here against Chapter 25's two-step function with the depletion kept
full = c.M25.two_step(1.0, p58, p58, lam59 + burn, inv.LIFE_S)
add("ni59.depletion", full, closed, "same", closed / full - 1.0)

# 6. sinking fund: closed form against summing 40 level payments
pay = m.sinking_payment(1.0, 0.05, 40.0)
bal = 0.0
for _ in range(40):
    bal = bal * 1.05 + pay
add("fund.sum", 1.0, bal, "rerun", bal - 1.0, "abs")

# 7. pool power: exact power-law pieces against a trapezoid on the same log-log curve
ex_p = m.interp_loglog_power_integral(l_fuel.T_D, l_fuel.P_TOT, 1.0, 3652.5)
tr_p = m.trapezoid_integral(l_fuel.T_D, l_fuel.P_TOT, 1.0, 3652.5)
add("pool.integral", ex_p, tr_p, "same", tr_p / ex_p - 1.0)

# 8. elements stored: rate x time against Chapter 14's printed count
add("pool.count", c.ELEMENTS_PER_YEAR * c.STORAGE_A, c.ELEMENTS_STORED, "consistency",
    c.ELEMENTS_PER_YEAR * c.STORAGE_A / c.ELEMENTS_STORED - 1.0)

# 9. log-uniform P95/median: exact against the normal approximation in ln
lo0, hi0 = c.A("records")["co_wppm_range_without_records"]
sig0 = m.log_uniform_sigma(lo0, hi0)
add("records.p95", (hi0 / lo0) ** 0.45, math.exp(1.645 * sig0), "same", math.exp(1.645 * sig0) / (hi0 / lo0) ** 0.45 - 1.0)

# 10. Currie: Chapter 30 function against the closed form 2.71 + 4.65 sqrt(B)
M30 = c.load(30, "model")
_, _, ld = M30.currie(250.0, 1.0, 1.645, 1.645)
add("currie.closed", ld, 2.71 + 4.65 * math.sqrt(250.0), "consistency", (2.71 + 4.65 * math.sqrt(250.0)) / ld - 1.0)

# 11. depth by bisection against a scan of the kerma curve on a 1 mm grid (a re-run of the same function)
d_bis = l_cut.depth(30.0, "1MeV", "frozen")
xs = np.arange(0.5, 4.0, 0.001)
mu = l_cut.mu_of("1MeV")
k = np.array([m.kerma_behind_water(l_cut.GAMMA, l_cut.piece_MBq(30.0), x, mu, l_cut.bfun_for("1MeV", "frozen")) for x in xs])
d_scan = float(xs[np.argmax(k <= l_cut.CUT["reference_kerma_uGy_h"])])
add("cut.scan", d_bis, d_scan, "rerun", d_scan - d_bis, "m")

# 13. mass balance of the waste streams: the sum of class masses against the sum of stream masses
sts = plan.streams(30.0)
tot = sum(s["mass_kg"] for s in sts)
by = {k_: sum(s["mass_kg"] for s in sts if s["class"] == k_) for k_ in "ABCD"}
add("waste.mass", tot, sum(by.values()), "consistency", sum(by.values()) / tot - 1.0)

# 14. activity ratios in steel against a published calculation: another program, reactor, flux and cycle; the cobalt
# content of our steel is set to the report's mean, and both use the same physics of capture and decay
import l_report  # noqa: E402

for key, (_, ours, theirs) in zip(("report.fe55", "report.ni63", "report.ni59"), l_report.ratios()):
    add(key, ours, theirs, "independent", ours / theirs - 1.0)

D = rows
if __name__ == "__main__":
    with open(os.path.join(c.ROOT, "companion", "ch68", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(D, fh, ensure_ascii=False, indent=1)
    r = c.Report()
    for x in D:
        r.line(f"{x['key']:16s} {x['label']:11s} r1={x['r1']:.6g} r2={x['r2']:.6g}")
        r.line(f"{'':16s} diff={x['diff']:+.4g} {x['unit']}")
    c.save(r, "checks")
