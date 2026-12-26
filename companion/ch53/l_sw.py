"""Lessons g-*: what statistics can say about software, why diversity does not
give independence, and a traceability-matrix check on an invented requirement
set (A-1045, tag c)."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
r.line("a design fault is a REGION of the input space, not a rate (toy, A-1045)")
LO, HI = 0.700, 0.702
rg0 = np.random.default_rng(5301)
NP = 4_000_000
uni = rg0.random(NP)
conc = np.where(rg0.random(NP) < 0.8, 0.65 + 0.10 * rg0.random(NP), rg0.random(NP))
for name, x, exact in (("uniform profile", uni, HI - LO),
                       ("80 percent of demands near the region", conc,
                        0.8 * (HI - LO) / 0.10 + 0.2 * (HI - LO))):
    ph = float(((x >= LO) & (x < HI)).mean())
    se_ = math.sqrt(ph * (1 - ph) / NP)
    r.line(name)
    r.line("  exact %.5f   sampled %.5f   se %.1e   n %d" % (exact, ph, se_, NP))
r.kv("ratio of the two exact pfds", (0.8 * (HI - LO) / 0.10 + 0.2 * (HI - LO)) / (HI - LO), ".3f")
r.line("same program, same fault: only the demand profile differs")
r.line()
r.line("layers of defect removal: stage detection fractions (assumed)")
det = [0.5, 0.4, 0.6, 0.5, 0.3]
easy_res = 1.0
hard_res = 1.0
for d_ in det:
    easy_res *= 1 - d_
    hard_res *= 1 - d_ / 4
mixed = 0.7 * easy_res + 0.3 * hard_res
r.kv("detection fractions of five stages", ", ".join("%.1f" % d_ for d_ in det), "")
r.kv("residual if every defect were 'easy'", easy_res, ".4f")
r.kv("residual of the hard class (detection / 4)", hard_res, ".4f")
r.kv("residual of a 70 / 30 easy / hard mix", mixed, ".4f")
r.kv("  mix / naive product", mixed / easy_res, ".2f")
r.kv("  share of the residue that is hard", 0.3 * hard_res / mixed, ".4f")
r.line()
r.line("failure-free demands needed:  n = ceil( ln(1-C) / ln(1-p) )")
rows = []
for p in (1e-2, 1e-3, 1e-4):
    rows.append([p] + [m.failure_free_demands(p, C) for C in (0.90, 0.95, 0.99)])
r.table(["p", "C=0.90", "C=0.95", "C=0.99"], rows, [".0e", "d", "d", "d"], [7, 9, 9, 9])
p0, C0 = c.SW["target_pfd"], c.SW["confidence"]
n0 = m.failure_free_demands(p0, C0)
r.kv("register case p, C", f"{p0:g}, {C0:g}", "")
r.kv("n", n0, "d")
r.kv("(1-p)^n", (1 - p0) ** n0, ".5f")
r.kv("p n (the 'rule of three' form)", p0 * n0, ".4f")
r.line()
r.line("if failures are seen: smallest n with P(at most r failures | p) <= 1-C")
for rr in (0, 1, 2):
    lo_n, hi_n = 1, 200000
    while lo_n < hi_n:
        mid_n = (lo_n + hi_n) // 2
        # exact binomial cumulative probability of at most rr failures
        tail = sum(math.comb(mid_n, j) * p0 ** j * (1 - p0) ** (mid_n - j) for j in range(rr + 1))
        if tail <= 1 - C0:
            hi_n = mid_n
        else:
            lo_n = mid_n + 1
    r.kv("p = 0.001, C = 0.95, failures allowed %d: n" % rr, lo_n, "d")
r.line()
r.line("sampled check of the confidence statement: draw n demands from a")
r.line("version whose TRUE pfd is exactly p; the chance of zero failures is 1-C")
rng = np.random.default_rng(5303)
NT = 400_000
fails = rng.binomial(n0, p0, size=NT)
frac0 = float((fails == 0).mean())
se0 = math.sqrt(frac0 * (1 - frac0) / NT)
r.kv("trials", NT, "d")
r.kv("fraction of trials with zero failures", frac0, ".5f")
r.kv("standard error of that fraction", se0, ".2e")
r.kv("1 - C", 1 - C0, ".5f")
r.kv("(sampled - (1-C)) / se", (frac0 - (1 - C0)) / se0, "+.2f")
r.line()
r.line("failure-free operating hours for a rate claim lambda < lam at C = 0.95")
for lam in (1e-3, 1e-4, 1e-5):
    h = m.failure_free_hours(lam, 0.95)
    r.line(f"lam = {lam:.0e} /h: {h:10.0f} h = {h/c.HOURS_PER_YEAR:8.2f} years")
r.line()
r.line("toy difficulty function (Eckhardt-Lee form), A-1045")
mass, th_h, th_e = c.SW["hard_region_mass"], c.SW["theta_hard"], c.SW["theta_easy"]
mean, joint, indep = m.eckhardt_lee(mass, th_h, th_e)
r.kv("hard mass, theta_hard, theta_easy", f"{mass}, {th_h}, {th_e}", "")
r.kv("single-version pfd  E[theta]", mean, ".5e")
r.kv("independence would give E[theta]^2", indep, ".5e")
r.kv("joint pfd of two versions E[theta^2]", joint, ".5e")
r.kv("joint / independent", joint / indep, ".3f")
var = mass * th_h**2 + (1 - mass) * th_e**2 - mean**2
r.kv("variance of theta", var, ".5e")
r.kv("E[theta]^2 + Var = E[theta^2] ?", indep + var, ".5e")
r.line()
NJ, CH = 40, 5_000_000
joint_hits = 0
for _ in range(NJ):
    hard = rng.random(CH) < mass
    th = np.where(hard, th_h, th_e)
    a = rng.random(CH) < th
    b = rng.random(CH) < th
    joint_hits += int((a & b).sum())
n_tot = NJ * CH
pj = joint_hits / n_tot
sej = math.sqrt(pj * (1 - pj) / n_tot)
r.kv("demands sampled", n_tot, "d")
r.kv("joint failures counted", joint_hits, "d")
r.kv("sampled joint pfd", pj, ".4e")
r.kv("standard error of the sampled joint pfd", sej, ".2e")
r.kv("(sampled - E[theta^2]) / se", (pj - joint) / sej, "+.2f")
r.line()
# traceability matrix, invented: 40 requirements, 30 design elements, 52 tests
NR, ND, NT_ = c.SW["n_requirements"], 30, 52
rg = np.random.default_rng(5304)
req = [f"R{i}" for i in range(1, NR + 1)]
des = [f"D{i}" for i in range(1, ND + 1)]
tst = [f"T{i}" for i in range(1, NT_ + 1)]
req2des = {q: [des[int(rg.integers(0, ND - 2))]] for q in req}
for q in req:
    if rg.random() < 0.35:
        req2des[q].append(des[int(rg.integers(0, ND - 2))])
req2des["R7"] = []                       # planted: requirement with no design element
des_t = {}
req2test = {}
used = 0
for q in req:
    if q in ("R12", "R30", "R31"):         # planted: no test
        req2test[q] = []
        continue
    k = 1 + int(rg.random() < 0.4)
    req2test[q] = [tst[(used + j) % (NT_ - 2)] for j in range(k)]
    used += k
tested = {t for v in req2test.values() for t in v}
with_des = {d for v in req2des.values() for d in v}
n_req_des = sum(1 for q in req if req2des[q])
n_req_test = sum(1 for q in req if req2test[q])
orphan_tests = [t for t in tst if t not in tested]
orphan_des = [d for d in des if d not in with_des]
r.line("traceability matrix, invented set")
r.kv("requirements", NR, "d")
r.kv("requirements with a design element", n_req_des, "d")
r.kv("requirements with a test", n_req_test, "d")
r.kv("forward coverage, design", n_req_des / NR, ".4f")
r.kv("forward coverage, test", n_req_test / NR, ".4f")
r.kv("requirements with no test", ",".join(q for q in req if not req2test[q]), "")
r.kv("requirements with no design", ",".join(q for q in req if not req2des[q]), "")
r.kv("tests tracing to no requirement", ",".join(orphan_tests), "")
r.kv("design elements tracing to no requirement", ",".join(orphan_des), "")
r.save(c.out("l_sw"))
c.publish(sw_n0=n0, sw_frac0=frac0, sw_se0=se0, sw_mean=mean, sw_joint=joint, sw_indep=indep,
          sw_joint_mc=pj, sw_joint_se=sej, sw_cov_test=n_req_test / NR, sw_cov_des=n_req_des / NR)
