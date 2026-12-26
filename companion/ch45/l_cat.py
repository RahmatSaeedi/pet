"""Lessons g-cat, g-limit: categories, hazard levels read from Chapter 42, capacity ratios, HCLPF, limit states."""
import math

import numpy as np
from statistics import NormalDist

import common as c
import model as m
from homayoun.report import Report

C = c.R("categories")
HC = c.R("hclpf")
pts = [(1 / 475.0, c.hv(42, "seismic.pga_475_a")), (1 / 2475.0, c.hv(42, "seismic.pga_2475_a")),
       (1 / 10000.0, c.hv(42, "seismic.pga_10000_a"))]
Hs = np.array([p[0] for p in pts])
As = np.array([p[1] for p in pts])
r = Report()
r.line("hazard points read from Chapter 42 (PGA g at annual exceedance rate)")
for h, a in pts:
    r.line(f"  H = {h:.4e} /a   PGA {a:.4f} g")
slopes = [math.log(Hs[i] / Hs[i + 1]) / math.log(As[i + 1] / As[i]) for i in range(2)]
r.kv("local slope p between points 1-2", slopes[0], ".4f")
r.kv("local slope p between points 2-3", slopes[1], ".4f")
r.line()
lh, la = np.log(Hs[::-1]), np.log(As[::-1])


def pga_at(h):
    """log-log interpolation / extrapolation of the three points."""
    x = math.log(h)
    if x < lh[0]:
        sl = (la[1] - la[0]) / (lh[1] - lh[0])
        return math.exp(la[0] + sl * (x - lh[0]))
    return math.exp(float(np.interp(x, lh, la)))


def local_p(h):
    x = math.log(h)
    i = 0 if x < lh[1] else 1
    return -(lh[i + 1] - lh[i]) / (la[i + 1] - la[i])


r.line("invented categories (not any standard's): design level from the curve")
r.line("cat   consequence   H_d /a    PGA_d g   local p")
rows = []
for nme, cons, h in zip(C["names"], C["consequence"], C["exceed_per_yr"]):
    rows.append((nme, h, pga_at(h), local_p(h)))
    r.line(f"{nme:<5} {cons:<10} {h:9.1e} {pga_at(h):9.4f} {local_p(h):8.3f}")
r.line()
r.line("target P_T = 0.1 H_d; median capacity / design = 10^(1/p) exp(p b^2/2)")
r.line("cat   beta=0.2    beta=0.4    beta=0.6    median cap. g at beta 0.4")
for nme, h, a, p in rows:
    cells = [(10.0 ** (1 / p)) * math.exp(p * b * b / 2) for b in (0.2, 0.4, 0.6)]
    r.line(f"{nme:<5} {cells[0]:9.4f} {cells[1]:11.4f} {cells[2]:11.4f} {cells[1]*a:14.4f}")
r.line()
r.kv("read: Ch 41 capacity/design, beta 0.4", c.hv(41, "seismic.capacity_over_design.beta_0p4"), ".4f")
r.kv("read: Ch 41 P_F over hazard, beta 0.4", c.hv(41, "seismic.pf_over_hazard.beta_0p4"), ".4f")
r.kv("read: Ch 42 P_F, median 1 g beta 0.4", c.hv(42, "risk.annual_PF_generic"), ".4e", "1/a")
r.kv("P_F over hazard by exp(p^2 b^2/2), p 3.5", math.exp(3.5 ** 2 * 0.16 / 2), ".4f")
r.line()
r.line("HCLPF = Am exp(-z (beta_R + beta_U)), 5 percent failure at 95 percent conf.")
z95 = NormalDist().inv_cdf(0.95)
r.kv("z for 95 percent", z95, ".4f")
for Am, (bR, bU) in [(HC["Am_g"], bb) for bb in HC["beta_cases"]]:
    h = Am * math.exp(-z95 * (bR + bU))
    r.line(f"  Am {Am:.2f} g  beta_R {bR:.2f}  beta_U {bU:.2f}: HCLPF {h:.4f} g  ({h/Am:.4f} Am)")
rng = np.random.default_rng(HC["seed"])
bR, bU = HC["beta_cases"][0]
Am = HC["Am_g"]
hcl = Am * math.exp(-z95 * (bR + bU))
n = HC["n_draws"]
Aq = Am * np.exp(bU * rng.standard_normal(n))
pf = np.array([NormalDist().cdf(math.log(hcl / x) / bR) for x in Aq])
frac = float(np.mean(pf <= 0.05))
se = math.sqrt(0.95 * 0.05 / n)
r.kv("share of epistemic draws with P_F(HCLPF) <= 0.05", frac, ".4f")
r.kv("expected share and standard error", 0.95, ".4f")
r.kv("standard error of the share", se, ".4f")
r.kv("n epistemic draws", n, "d")
r.kv("difference in standard errors", (frac - 0.95) / se, "+.2f")
r.save(c.out("l_cat"))
c.publish(cat_ratio_D=(10.0 ** (1 / rows[3][3])) * math.exp(rows[3][3] * 0.16 / 2), cat_p1=slopes[0], cat_p2=slopes[1], hclpf_a=hcl, hclpf_frac=frac, hclpf_se=se, cat_pga_D=rows[3][2], cat_pga_A=rows[0][2],
          cat_cap_D=((10.0 ** (1 / rows[3][3])) * math.exp(rows[3][3] * 0.16 / 2)) * rows[3][2])
