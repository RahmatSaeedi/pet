"""Lesson g-met: the meteorological record of a site: wind rose, joint frequency, a percentile of
an illustrative dilution index, and how many years of record the percentile needs.

The hourly record is synthetic (A-828): Weibull speed, von Mises mixture direction, stability from speed.
The index X = s_class / u is NOT a dispersion model (Chapter 39 owns dispersion); it only gives a
quantity whose distribution over hours can be studied.
"""
from __future__ import annotations

import math

import numpy as np

import common as c

Report = c.Report
M = c.MET
CLASSES = ("unstable", "neutral", "stable")
S_OF = {"unstable": M["s_unst"], "neutral": M["s_neut"], "stable": M["s_stab"]}


def record(years, seed):
    rng = np.random.default_rng(seed)
    n = int(years * 8766)
    u = M["weib_c_ms"] * rng.weibull(M["weib_k"], n)
    u = np.maximum(u, M["calm_floor_ms"])
    prev = rng.random(n) < M["prev_w"]
    d = np.where(prev, np.degrees(rng.vonmises(math.radians(M["prev_dir_deg"]) - math.pi, M["prev_kappa"], n)) + 180.0,
                 rng.uniform(0, 360, n)) % 360.0
    p_st = M["stab_p0"] * np.exp(-u / M["stab_u0"])
    p_un = 0.25 * (1 - p_st)
    x = rng.random(n)
    cls = np.where(x < p_st, 2, np.where(x < p_st + p_un, 0, 1))
    yr = np.repeat(np.arange(int(years)), 8766)[:n]
    return u, d, cls, yr


# [start: percentile]
def percentile_index(u, cls, q):
    """q-th percentile over hours of X = s_class / u.

    Larger X means poorer dilution."""
    s = np.array([M["s_unst"], M["s_neut"], M["s_stab"]])[cls]
    return float(np.percentile(s / u, q))
# [end: percentile]


def main():
    r = Report()
    u, d, cls, yr = record(M["years"], M["seed"])
    n = len(u)
    r.line(f"{M['years']} years = {n} hourly records (synthetic); mean speed {u.mean():.2f} m/s, "
           f"median {np.median(u):.2f}")
    r.line(f"Weibull mean c Gamma(1+1/k) = {M['weib_c_ms'] * math.gamma(1 + 1 / M['weib_k']):.3f} m/s")
    r.line()
    r.line("wind rose: frequency of the wind blowing FROM each 22.5-degree sector [%]")
    sec = ((d + 11.25) // 22.5).astype(int) % 16
    cnt = np.bincount(sec, minlength=16) / n
    names = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"]
    r.table(["from"] + names[:8], [["%"] + [100 * x for x in cnt[:8]]], ["s"] + [".2f"] * 8)
    r.table(["from"] + names[8:], [["%"] + [100 * x for x in cnt[8:]]], ["s"] + [".2f"] * 8)
    r.line(f"largest sector: {names[int(np.argmax(cnt))]} {100 * cnt.max():.2f} %; uniform would be {100 / 16:.2f} %")
    r.line()
    r.line("joint frequency of speed class and stability [%]")
    edges = [0, 2, 4, 6, 10, 100]
    rows = []
    for i in range(len(edges) - 1):
        sel = (u >= edges[i]) & (u < edges[i + 1])
        rows.append([f"{edges[i]}-{edges[i + 1] if edges[i + 1] < 100 else 'inf'}"] + [100 * float((sel & (cls == k)).mean()) for k in range(3)])
    r.table(["u [m/s]"] + list(CLASSES), rows, ["s", ".2f", ".2f", ".2f"])
    r.line(f"stable fraction overall {100 * (cls == 2).mean():.1f} %, neutral {100 * (cls == 1).mean():.1f} %, "
           f"unstable {100 * (cls == 0).mean():.1f} %")
    r.line()
    s = np.array([M["s_unst"], M["s_neut"], M["s_stab"]])[cls]
    x = s / u
    r.line("illustrative index X = s_class/u: percentiles over all hours")
    qs = (50, 90, 95, 99, 99.5)
    r.table(["percentile"] + [str(q) for q in qs], [["X"] + [float(np.percentile(x, q)) for q in qs]], ["s"] + [".3f"] * len(qs))
    toward = (M["site_dir_deg"] + 180.0) % 360.0  # wind FROM this direction blows toward the site
    dd = np.abs(((d - toward) + 180) % 360 - 180)
    inside = dd <= 11.25
    r.line(f"site lies toward {M['site_dir_deg']:.0f} deg of the source: wind from {toward:.0f} deg (+-11.25) blows toward it")
    r.line(f"  fraction of hours in that sector: {100 * inside.mean():.2f} %")
    r.line(f"  95th percentile of X inside the sector: {float(np.percentile(x[inside], 95)):.3f} (all hours: {float(np.percentile(x, 95)):.3f})")
    c.publish(met_n=n, met_sector_frac=float(inside.mean()), met_p95=float(np.percentile(x, 95)),
              met_p95_sector=float(np.percentile(x[inside], 95)), met_p995=float(np.percentile(x, 99.5)),
              met_max_sector=float(cnt.max()), met_stable=float((cls == 2).mean()))
    r.line()
    r.line("how the 95th and 99.5th percentiles scatter with the record length")
    r.line("(independent records of k years, 400 each; sd over records)")
    rows = []
    for k in (1, 2, 5, 10):
        v95, v995 = [], []
        for j in range(400):
            uu, dd_, cc, _ = record(k, 90000 + 1000 * k + j)
            ss = np.array([M["s_unst"], M["s_neut"], M["s_stab"]])[cc]
            xx = ss / uu
            v95.append(np.percentile(xx, 95))
            v995.append(np.percentile(xx, 99.5))
        rows.append([k, np.mean(v95), np.std(v95, ddof=1) / np.mean(v95), np.mean(v995), np.std(v995, ddof=1) / np.mean(v995)])
    r.table(["years", "mean P95", "rel sd P95", "mean P99.5", "rel sd P99.5"], rows, ["d", ".3f", ".4f", ".3f", ".4f"])
    c.publish(met_scatter=[[float(v) for v in row] for row in rows])
    r.save(c.out("l_met"))


if __name__ == "__main__":
    main()
