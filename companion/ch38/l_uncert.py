"""Lesson i-uncert: Monte Carlo propagation of lognormal uncertainty through
the cut sets of the heat-removal tree (power lost) and the shutdown tree, with
and without the state-of-knowledge correlation of identical components. Every
row prints the standard error of the quantity compared and the sample count."""
import math
import common as c
import model as m
from homayoun.report import Report


def setup(tree, top, house, p):
    mcs = m.mocus(tree, top, house)
    efs = {}
    for e in {e for cs in mcs for e in cs}:
        efs[e] = (c.UNC["ef_hep"] if e in ("OPER", "MAKEUP") or e.startswith("CCF")
                  else (1.0 if e == "NOREC" else c.UNC["ef_component"]))
    return mcs, efs


GROUPS = {"R1": "rod", "R2": "rod", "R3": "rod", "R4": "rod", "SA": "sens", "SB": "sens",
          "LA": "logic", "LB": "logic", "PAS": "ps", "PBS": "ps", "PAR": "pr",
          "PBR": "pr", "SPA": "sp", "SPB": "sp"}


def analytic_mean(mcs, p, efs, groups):
    """Exact mean of the rare-event sum for independent lognormals: a group
    drawn k times in a cut set contributes m^k exp(sigma^2 k(k-1)/2)."""
    tot = 0.0
    for cs in mcs:
        cnt, term = {}, 1.0
        for e in cs:
            g = groups.get(e, e)
            cnt[g] = cnt.get(g, 0) + 1
            term *= p[e]
        for g, k in cnt.items():
            e0 = next(e for e in cs if groups.get(e, e) == g)
            s = math.log(efs[e0]) / m.Z95
            term *= math.exp(s * s * k * (k - 1) / 2)
        tot += term
    return tot


N = int(c.UNC["mc_n"])
r = Report()
r.line(f"lognormal inputs (means = point values), N = {N} samples per row")
r.line()
rows = []
for name, tree, top, house, p in (
        ("heat removal | loss of power", c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP, c.dhr_p()),
        ("shutdown", c.SD_TREE, "SD_FAIL", None, c.sd_p())):
    mcs, efs = setup(tree, top, house, p)
    point = m.rare_event(mcs, p)
    for lab, grp in (("independent", None), ("identical share a draw", GROUPS)):
        x = m.mc_rare_event(mcs, p, efs, N, c.rng(3), groups=grp)
        mean, se, q5, q50, q95 = m.summarize(x)
        an = analytic_mean(mcs, p, efs, grp or {})
        rows.append([f"{name}, {lab}", point, mean, se, an, q5, q50, q95])
for row in rows:
    r.line(row[0])
    r.kv("  point estimate (means in)", row[1], ".4e")
    r.kv("  MC mean", row[2], ".4e")
    r.kv("  standard error of the MC mean", row[3], ".1e")
    r.kv("  analytic mean (same model)", row[4], ".4e")
    r.kv("  (MC - analytic) / standard error", (row[2] - row[4]) / row[3], ".2f")
    r.kv("  5 % / 50 % / 95 %", f"{row[5]:.2e} / {row[6]:.2e} / {row[7]:.2e}")
    r.kv("  95 % / 5 % ratio", row[7] / row[5], ".1f")
r.line()
r.line("heat removal, power lost: every input at its own 95th percentile")
mcs, efs = setup(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP, c.dhr_p())
hi = {e: v * math.exp(m.Z95 * math.log(efs[e]) / m.Z95 - (math.log(efs[e]) / m.Z95) ** 2 / 2)
      for e, v in c.dhr_p().items() if e in efs}
r.kv("  sum of the cut sets", m.rare_event(mcs, hi), ".2e")
r.kv("  95 % value of the samples", rows[0][7], ".2e")
r.kv("  ratio", m.rare_event(mcs, hi) / rows[0][7], ".1f")
r.save(c.out("l_uncert"))
c.publish(unc_mean=rows[0][2], unc_se=rows[0][3], unc_analytic=rows[0][4])

# state-of-knowledge correlation in the smallest case: two identical trains,
# independent parts only, q = 3e-3 (mean), EF = 3 (analytic E[q^2] = m^2 e^{sigma^2})
r2 = Report()
q, ef = 3.0e-3, c.UNC["ef_component"]
mcs2 = [frozenset({"A", "B"})]
p2, efs2 = {"A": q, "B": q}, {"A": ef, "B": ef}
sig = math.log(ef) / m.Z95
r2.line(f"two identical trains, P = q_A q_B, q mean {q:g}, EF {ef:g}, N = {N}")
for lab, grp in (("independent draws", None), ("one shared draw", {"A": "g", "B": "g"})):
    x = m.mc_rare_event(mcs2, p2, efs2, N, c.rng(4), groups=grp)
    mean, se, q5, q50, q95 = m.summarize(x)
    an = q * q * (math.exp(sig * sig) if grp else 1.0)
    r2.kv(f"{lab}: MC mean", mean, ".4e")
    r2.kv("  standard error of the mean", se, ".1e")
    r2.kv("  analytic mean (same model)", an, ".4e")
    r2.kv("  (MC - analytic) / standard error", (mean - an) / se, ".2f")
    r2.kv("  point estimate q^2", q * q, ".4e")
    r2.kv("  5 % / 95 %", f"{q5:.2e} / {q95:.2e}")
r2.kv("exp(sigma^2) = mean ratio, shared / independent", math.exp(sig * sig), ".4f")
for e in (3.0, 5.0, 10.0):
    s = math.log(e) / m.Z95
    r2.kv(f"EF {e:g}: two / three identical parts in one cut", f"{math.exp(s * s):.3f} / {math.exp(3 * s * s):.2f}")
r2.save(c.out("l_sokc"))
