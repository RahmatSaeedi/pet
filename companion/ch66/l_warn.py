r"""Chapter 66: does the spare part arrive before the failure?  Wear index of A-1305 with a drift that differs from machine
to machine (A-1319), readings every 14 d, alert at a, part supply time 30 d (A-1307).  Raw strings only."""
import math

import numpy as np

import common as c

MAIN = __name__ == "__main__"
C, WR = c.CM, c.A("warning")
D, NU, SW, SM = C["threshold"], C["drift_per_d"], C["process_sd"], C["meas_sd"]
TL, TLSD = float(c.LG["lead_d"]), float(WR["lead_log_sd"])
CVD, TAU = float(WR["drift_cv"]), float(WR["reading_d"])
DT = 1.0
SH = 0.5826 * SW * math.sqrt(DT)
LEVELS = (3.0, 4.0, 5.0, 6.0, 7.0, 8.0)


def lives(n, cvd, rng, d=D, nu=NU, sw=SW, sm=SM, tau=TAU, levels=LEVELS, horizon=4000.0):
    """failure age and alert age (one column per level) of n machines; drift lognormal with mean nu and cv cvd"""
    s = math.sqrt(math.log(1 + cvd ** 2))
    v = nu * np.exp(s * rng.standard_normal(n) - s * s / 2) if cvd else np.full(n, nu)
    x = np.zeros(n)
    tf = np.full(n, np.inf)
    ta = np.full((n, len(levels)), np.inf)
    lv = np.array(levels)
    every = max(1, int(round(tau / DT)))
    k = 0
    while k * DT < horizon and not np.isfinite(tf).all():
        k += 1
        x += v * DT + sw * math.sqrt(DT) * rng.standard_normal(n)
        if k % every == 0:
            y = x + sm * rng.standard_normal(n)
            new = (y[:, None] >= lv) & ~np.isfinite(ta) & ~np.isfinite(tf)[:, None]
            ta[new] = k * DT
        fail = (x >= d - SH) & ~np.isfinite(tf)
        tf[fail] = k * DT
    return tf, ta


r = c.Rep()
r.kv("same drift for all: mean, sd of life (formula)", D / NU, ".0f", "d")
r.kv("sd (formula)", math.sqrt(D * SW ** 2 / NU ** 3), ".1f", "d")
r.kv("drift differs with cv, no process noise: sd about cv x mean", CVD * D / NU, ".0f", "d")
RES = {}
if MAIN:
    rng = np.random.default_rng(6614)
    N = 40000
    for nm, cvd in (("same drift", 0.0), ("drift differs, cv %.1f" % CVD, CVD)):
        tf, ta = lives(N, cvd, rng)
        ok = np.isfinite(tf)
        r.line("")
        r.line(f"{nm}: {ok.mean():.4f} reached the limit; life mean {tf[ok].mean():.1f} d, sd {tf[ok].std():.1f} d, 5 % {np.percentile(tf, 5):.0f} d, 50 % {np.percentile(tf, 50):.0f} d")
        r.line("alert at a: P(alert before failure), P(part in time), median warning, age at alert / life (mean)")
        for j, a in enumerate(LEVELS):
            w = tf - ta[:, j]
            hit = w > 0
            tl = TL * np.exp(TLSD * rng.standard_normal(N) - TLSD ** 2 / 2)
            q = [float(hit.mean()), float((w >= TL).mean()), float((w >= tl).mean()), float(np.median(np.where(hit, w, 0))),
                 float((np.minimum(ta[:, j], tf) / tf)[ok].mean())]
            RES[(cvd, a)] = q
            r.line(f"  a {a:.0f}: {q[0]:.3f}  fixed 30 d {q[1]:.3f}  lognormal mean 30 d {q[2]:.3f}  warning {q[3]:5.0f} d  used {q[4]:.2f}")
        T = float(np.quantile(tf, (tf <= ta[:, 3]).mean()))
        r.line(f"  renewal at a fixed age with the same share of failures as alert 6: age {T:.0f} d, mean run {np.minimum(tf, T).mean():.0f} d; with alert 6 mean run {np.minimum(tf, ta[:, 3]).mean():.0f} d")
    r.line("")
    r.line("Every input varied (drift cv 0 to 0.6), 400 cases of 2000 machines: P(part in time) falls when a goes 4 -> 6 -> 8?")
    for w in (0.10, 0.25, 0.50):
        a1 = a2 = a3 = 0
        for _ in range(400):
            f = lambda: 1 + w * (2 * rng.random() - 1)
            d = D * f()
            tl = TL * f()
            tf, ta = lives(2000, 0.6 * rng.random(), rng, d, NU * f(), SW * f(), SM * f(), TAU * f(), (0.4 * d, 0.6 * d, 0.8 * d), 3000.0)
            p = [float((np.where(np.isfinite(ta[:, j]), tf, 0) - np.where(np.isfinite(ta[:, j]), ta[:, j], 0) >= tl).mean()) for j in range(3)]
            used = [float((np.minimum(ta[:, j], tf) / np.minimum(tf, 3000.0)).mean()) for j in range(3)]
            a1 += p[0] >= p[1] >= p[2]
            a2 += used[0] < used[1] < used[2]
            a3 += p[2] < 0.9
        r.line(f"+-{100 * w:.0f} %: falls {a1 / 400:.3f}; less life thrown away with a higher level {a2 / 400:.3f}; below 0.9 at 0.8 of the limit {a3 / 400:.3f}")
    r.save(c.out("l_warn"))
