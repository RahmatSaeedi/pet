"""Lesson f-wind: Gumbel return levels of the annual maximum wind, the gust factor, and the
conversion between averaging times.

Annual maxima of the 10-minute mean wind at 10 m are synthetic Gumbel values (A-824). The gust factor is built from the
Gumbel limit of the maximum of a Gaussian record (peak factor), the variance of a
moving average with exponential autocorrelation, and a simple count of up-crossings of the mean;
the process itself is then simulated as a check.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report
W = c.WIND


def main():
    r = Report()
    rng = np.random.default_rng(W["seed"])
    n = W["n_years"]
    x = W["loc_ms"] - W["scale_ms"] * np.log(-np.log(rng.random(n)))
    from l_fit import gumbel_mle
    loc, sc = gumbel_mle(x)
    r.line(f"{n} annual maxima of the 10-min mean wind at 10 m [m/s]: mean {x.mean():.2f}, sd {x.std(ddof=1):.2f}")
    r.line(f"ML Gumbel: loc = {loc:.3f}, scale = {sc:.3f} m/s (generating {W['loc_ms']}, {W['scale_ms']})")
    rows = []
    for T in (2.0, 10.0, 50.0, 100.0, 475.0, 10000.0):
        y = m.y_of_T(T)
        se = sc * math.sqrt(m.var_factor(y) / n)
        rows.append([T, loc + sc * y, se, loc + sc * y - 1.96 * se, loc + sc * y + 1.96 * se,
                     W["loc_ms"] + W["scale_ms"] * y])
    r.table(["T [a]", "V_T [m/s]", "se", "lo 95%", "hi 95%", "truth"], rows, [".0f", ".2f", ".2f", ".2f", ".2f", ".2f"])
    c.publish(wind_rows=[[float(v) for v in row] for row in rows])
    c.publish(wind_loc=loc, wind_sc=sc, wind_V50=rows[2][1], wind_V1e4=rows[5][1], wind_se50=rows[2][2],
              wind_se1e4=rows[5][2], wind_truth1e4=rows[5][5], wind_n=n)
    r.line()
    I, Ti_, tavg = W["turb_int"], W["length_scale_m"] / W["mean_ms"], W["t_avg_s"]
    r.line(f"turbulence intensity I = {I}, integral time T_i = L/V = {Ti_:.1f} s, mean over {tavg:.0f} s")
    rows = []
    for tau in (0.5, 1.0, 3.0, 10.0, 30.0, 60.0):
        vr = m.avg_variance_ratio(tau, Ti_)
        neff = max(tavg / (tau + 2 * Ti_), 1.0001)
        pf = m.peak_factor(neff)
        G = m.gust_factor(tau, tavg, I, Ti_)
        rows.append([tau, vr, neff, pf, G])
    r.table(["tau [s]", "var ratio", "N cross", "peak g", "G(tau)"], rows, [".1f", ".4f", ".1f", ".3f", ".4f"])
    g3 = rows[2][4]
    r.line(f"G(3 s) = {g3:.4f}; G(60 s) = {rows[5][4]:.4f}; ratio 3 s to 60 s = {g3 / rows[5][4]:.4f}")
    n3 = tavg / (3.0 + 2 * Ti_)
    r.line(f"peak of a process with {n3:.1f} up-crossings: {m.peak_factor(n3):.2f} sd; "
           f"largest of {n3:.1f} independent normal numbers: {m.max_of_normals(n3):.2f} sd")
    # the process itself: exponential autocorrelation, step 0.1 s, ten minutes, 4000 times
    from scipy.signal import lfilter
    dt, runs = 0.1, 4000
    ph = math.exp(-dt / Ti_)
    nt = int(tavg / dt)
    rs = np.random.default_rng(4215)
    sim = {1.0: [], 3.0: [], 10.0: [], 60.0: []}
    ncr = []
    for _ in range(runs):
        e = rs.standard_normal(nt + 600) * math.sqrt(1 - ph * ph)
        e[0] = rs.standard_normal()
        u = np.concatenate([[0.0], np.cumsum(lfilter([1.0], [1.0, -ph], e))])
        for t in sim:
            k = int(round(t / dt))
            a_ = (u[k:nt + k] - u[:nt]) / k
            sim[t].append(a_.max())
            if t == 3.0:
                ncr.append(int(((a_[1:] > 0) & (a_[:-1] <= 0)).sum()))
    sg = {t: 1 + I * float(np.mean(v)) for t, v in sim.items()}
    r.line(f"simulation of the process ({runs} times ten minutes): " + ", ".join(f"G({t:.0f} s) = {v:.3f}" for t, v in sg.items()))
    r.line(f"  up-crossings of the mean by the 3-s average: {np.mean(ncr):.1f} in ten minutes; model over simulation at 3 s {g3 / sg[3.0]:.3f}")
    c.publish(wind_N3=n3, wind_G3_sim=sg[3.0], wind_max_indep=m.max_of_normals(n3))
    c.publish(wind_G3=g3, wind_G60=rows[5][4], wind_G1=rows[1][4])
    r.line()
    r.line("sensitivity of the 3-s gust factor to the two assumptions")
    rows = []
    for Ii in (0.10, 0.15, 0.20):
        rows.append([f"I = {Ii}", m.gust_factor(3.0, tavg, Ii, Ti_)])
    for L in (50.0, 100.0, 200.0):
        rows.append([f"L = {L:.0f} m", m.gust_factor(3.0, tavg, I, L / W["mean_ms"])])
    r.table(["case", "G(3 s)"], rows, ["s", ".4f"])
    r.line()
    V50, V1e4 = c.pub_load()["wind_V50"], c.pub_load()["wind_V1e4"]
    r.line(f"3-s gust speed for the 50-a and 1e4-a 10-min means: {V50 * g3:.1f} and {V1e4 * g3:.1f} m/s")
    q = lambda V: 0.5 * 1.2 * V * V
    r.line(f"dynamic pressure q = 0.5 rho V^2 (rho = 1.2 kg/m3): {q(V1e4 * g3):.0f} Pa at the 1e4-a gust, "
           f"{q(V50 * g3):.0f} Pa at the 50-a gust; ratio {q(V1e4 * g3) / q(V50 * g3):.2f}")
    c.publish(wind_gust50=V50 * g3, wind_gust1e4=V1e4 * g3, wind_q_ratio=q(V1e4) / q(V50))
    write_csv(c.csv("gust"), ["tau", "G"], [[t, m.gust_factor(t, tavg, I, Ti_)] for t in np.logspace(-0.3, math.log10(600), 30)])
    r.save(c.out("l_wind"))


if __name__ == "__main__":
    main()
