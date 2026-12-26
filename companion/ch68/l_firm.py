r"""What survives when the invented inputs move.  Uniform changes of 10, 25 and 50 per cent, alone and together, and
two changes of form (depth profile with a hump, work without classes).  Only cases that can differ are counted."""
import math

import numpy as np

import common as c
import inventory as inv
import l_twowalls as z
import plan

N, SEED = 20000, 68
T = z.T
GAP, REL = plan.CON["base_gap_cm"], c.WATER_RELAX_CM
TB = c.A("nureg3474")
DX = np.array(TB["bioshield_depth_cm"])
EUX = np.array(TB["bioshield_Eu152_Ci_g"])
L_TAIL = (DX[3] - DX[2]) / math.log(EUX[2] / EUX[3])
HUMP = EUX[2] / EUX[0] * math.exp(DX[2] / L_TAIL)      # tail drawn back to the face, over the face value


def depth_hump(co, eu, t):
    """Depth with the shape of the published profile: tail S0 HUMP exp(-x/L), valid beyond about 20 cm."""
    s = z.index(co, eu, t) * HUMP
    return L_TAIL * math.log(s) if s > math.exp(DX[2] / L_TAIL) else float("nan")


def share(co, eu, t=T):
    d0 = z.depth(co, eu, 1.0, 0.0)
    return float("nan") if d0 == 0.0 else z.depth(co, eu, 1.0, t) / d0


def water(dgap=1.0, drel=1.0):
    return math.exp(-GAP * dgap / (REL * drel) + GAP / REL)


if __name__ == "__main__":
    r = c.Report()
    r.line("share of the pool-wall depth that is left after the waiting time")
    r.kv("base", share(z.CO, z.EU), ".4f")
    r.line("one input at a time ('-' = no concrete above the reference even today)")
    rows = []
    for nm, f in (("water distance", lambda k: (water(dgap=k),) * 2), ("water length", lambda k: (water(drel=k),) * 2),
                  ("flux, slow/fast, ref, years", lambda k: (k, k)), ("cobalt trace", lambda k: (k, 1.0)), ("europium trace", lambda k: (1.0, k))):
        row = [nm]
        for k in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5):
            a, b = f(k)
            x = share(z.CO * a, z.EU * b)
            row.append("-" if math.isnan(x) else f"{x:.3f}")
        rows.append(row)
    r.table(["input", "x0.5", "x0.75", "x0.9", "x1.1", "x1.25", "x1.5"], rows, ["s"] * 7)
    r.line("the 1/e length in concrete does not enter the share at all")
    r.line()
    rng = np.random.default_rng(SEED)
    rows = []
    for p in (0.10, 0.25, 0.50):
        U = 1.0 + p * (2.0 * rng.random((N, 7)) - 1.0)
        fr = []
        for u in U:
            k = water(u[0], u[1]) * u[2] * u[3] / u[4]
            fr.append(share(z.CO * k * u[5], z.EU * k * u[6]))
        fr = np.array(fr)
        ok = fr[~np.isnan(fr)]
        rows.append([p, np.isnan(fr).mean(), (ok > 0.5).mean(), (ok == 0).mean(), np.quantile(ok, 0.05), np.quantile(ok, 0.5), np.quantile(ok, 0.95)])
    r.table(["change", "no concrete", "over half", "zero", "q05", "q50", "q95"], rows, [".2f"] + [".4f"] * 6)
    r.line(f"all together, {N} draws, seed {SEED}; shares of cases with concrete today")
    r.line("the same with the water distance and the water length known")
    rows = []
    for p in (0.10, 0.25, 0.50):
        U = 1.0 + p * (2.0 * rng.random((N, 5)) - 1.0)
        ok = np.array([share(z.CO * u[0] * u[1] / u[2] * u[3], z.EU * u[0] * u[1] / u[2] * u[4]) for u in U])
        rows.append([p, (ok > 0.5).mean(), ok.min(), ok.max()])
    r.table(["change", "over half", "min", "max"], rows, [".2f"] + [".4f"] * 3)
    r.line()
    r.line("wide ranges, log-uniform: Co 1.1 to 31 ppm, Eu 0.11 to 1.2 ppm (Chapter 59),")
    r.line("ratio slow/fast 0.05 to 5; first alone, then together")
    lu = lambda a, b: np.exp(rng.uniform(math.log(a), math.log(b), N))
    ones = np.ones(N)
    co, eu, ka = lu(1.1, 31.0) / 10.0, lu(0.11, 1.2) / 1.0, lu(0.05, 5.0) / plan.CON["kappa_th_over_fast"]
    rows = []
    for nm, a, b in (("cobalt, europium", co, eu), ("slow/fast ratio", ka, ka), ("all three", co * ka, eu * ka)):
        x = np.array([share(z.CO * p, z.EU * q) for p, q in zip(a, b)])
        d = np.array([z.depth(z.CO * p, z.EU * q, z.L68, 0.0) for p, q in zip(a, b)])
        rows.append([nm, (x > 0.5).mean(), np.quantile(x, 0.05), np.quantile(x, 0.95), np.quantile(d, 0.05), np.quantile(d, 0.95)])
    r.table(["moved", "over half", "q05", "q95", "cm q05", "cm q95"], rows, ["s", ".4f", ".3f", ".3f", ".1f", ".1f"])
    r.line()
    lo, hi = 1.0, z.index(z.CO, z.EU, 0.0)
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        k = mid / z.index(z.CO, z.EU, 0.0)
        lo, hi = (lo, mid) if share(z.CO * k, z.EU * k) > 0.5 else (mid, hi)
    r.kv("sum of ratios at the face where exactly half is left", hi, ".1f")
    r.kv("  = base divided by", z.index(z.CO, z.EU, 0.0) / hi, ".1f")
    r.kv("  = more water, cm", REL * math.log(z.index(z.CO, z.EU, 0.0) / hi), ".1f", "cm")
    r.line()
    r.line("form: the published profile with a hump instead of one exponential")
    r.kv("1/e length between 24 and 55 cm, Eu-152", L_TAIL, ".2f", "cm")
    r.kv("tail drawn back to the face over the face value", HUMP, ".2f")
    d0, d1 = depth_hump(z.CO, z.EU, 0.0), depth_hump(z.CO, z.EU, T)
    r.kv("depth today", d0, ".1f", "cm")
    r.kv("depth after waiting", d1, ".1f", "cm")
    r.kv("share left", d1 / d0, ".4f")
    r.line()
    r.line("cyclotron wall of Chapter 59: cm left after waiting, flux times 1, 2, 3.9")
    for k in (1.0, 2.0, 3.9):
        r.kv(f"  x {k:g}: today, left, year of zero",
             f"{z.depth(z.CO59 * k, z.EU59 * k, z.L59, 0):.1f} / {z.depth(z.CO59 * k, z.EU59 * k, z.L59, T):.1f} / {z.zero_year(z.CO59 * k, z.EU59 * k):.1f}")
    r.line()
    r.line("money: bill of a wall of stone (interest alone) against decay alone")
    r.line("moved: rate, guard, waiting time, share of today's work that is left")
    rows = []
    for nm, w in (("smooth", z.W_SMOOTH), ("classes", z.W_CLASS)):
        for p in (0.10, 0.25, 0.50):
            U = 1.0 + p * (2.0 * rng.random((N, 4)) - 1.0)
            st = np.array([z.bill(1.0, z.S * u[1], z.R * u[0], T * u[2]) for u in U])
            de = np.array([min(1.0, w * u[3]) + z.S * u[1] * T * u[2] for u in U])
            rows.append([nm, p, (st < 1.0).mean(), (st < de).mean()])
    r.table(["work", "change", "stone < today", "stone < decay"], rows, ["s", ".2f", ".4f", ".4f"])
    r.line("stone < today whenever the guard costs less per year than the rate")
    c.save(r, "l_firm")
