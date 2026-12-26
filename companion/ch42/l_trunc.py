"""Lesson d-trunc: the truncated Gutenberg-Richter law and why an untruncated one is impossible.

Moment of the mean event, moment rate against the tectonic budget of a fault,
and the effect of Mmax on the tail. Rigidity and fault area are teaching values.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report

MU_PA = 3.0e10        # rigidity, Pa (teaching value, tag c; quoted in the lesson)
FAULT_W_KM = 15.0     # seismogenic width, km (teaching value)


# [start: moment]
def mean_moment(beta, m0, mu):
    """E[M0] = 10^9.1 * integral of exp(c m) f(m) dm, c = 1.5 ln 10.

    Closed form."""
    cc = 1.5 * math.log(10.0)
    den = 1.0 - math.exp(-beta * (mu - m0))
    num = math.exp((cc - beta) * mu) - math.exp((cc - beta) * m0)
    return 10 ** 9.1 * beta * math.exp(beta * m0) * num / ((cc - beta) * den)
# [end: moment]


def main():
    r = Report()
    F = c.FAULT
    beta = m.beta_of_b(F["b"])
    cc = 1.5 * math.log(10.0)
    r.line(f"fault source: b = {F['b']}, beta = {beta:.4f}, c = 1.5 ln10 = {cc:.4f}")
    r.line(f"beta < c, so the UNTRUNCATED mean moment diverges: integrand ~ exp({cc - beta:.3f} m)")
    r.line()
    r.line("P(M > x) for the fault law, untruncated against truncated at Mmax = %.1f" % F["mu"])
    rows = []
    for x in (5.5, 6.0, 6.5, 7.0, 7.2):
        pu = math.exp(-beta * (x - F["m0"]))
        pt = (math.exp(-beta * (x - F["m0"])) - math.exp(-beta * (F["mu"] - F["m0"]))) / (1 - math.exp(-beta * (F["mu"] - F["m0"])))
        rows.append([x, pu, pt, pt / pu])
    r.table(["x", "untruncated", "truncated", "ratio"], rows, [".1f", ".5f", ".5f", ".4f"])
    r.line()
    r.line("mean moment per event E[M0] and the share carried by the top magnitudes")
    e_m0 = mean_moment(beta, F["m0"], F["mu"])
    mm = np.linspace(F["m0"], F["mu"], 4001)
    f = m.gr_pdf(mm, beta, F["m0"], F["mu"])
    w = m.moment_of(mm) * f
    cum = np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(mm))])
    r.line(f"E[M0] closed form        = {e_m0:.4e} N m  ({math.log10(e_m0):.3f} in log10)")
    r.line(f"E[M0] trapezoid, 4000 st. = {cum[-1]:.4e} N m  rel diff {cum[-1] / e_m0 - 1:+.2e}")
    r.line(f"magnitude of the mean-moment event: M = {(math.log10(e_m0) - 9.1) / 1.5:.2f}")
    for lo in (6.0, 6.5, 7.0):
        share = 1 - float(np.interp(lo, mm, cum)) / cum[-1]
        r.line(f"  share of moment from events with M > {lo}: {share:.3f}")
    r.line()
    nu = F["nu"]
    mdot = nu * e_m0
    L = (F["x2"] - F["x1"]) * 1e3
    area = L * FAULT_W_KM * 1e3
    slip = mdot / (MU_PA * area)
    r.line(f"moment rate = nu E[M0] = {mdot:.3e} N m/a")
    r.line(f"fault {F['x2'] - F['x1']:.0f} km x {FAULT_W_KM:.0f} km, rigidity {MU_PA:.1e} Pa")
    r.line(f"implied slip rate = Mdot/(mu A) = {slip * 1e3:.2f} mm/a")
    r.line()
    r.line("sensitivity of the moment rate to Mmax (nu, b, m0 fixed)")
    rows = []
    for mu in (6.8, 7.0, 7.3, 7.6, 7.9):
        e = mean_moment(beta, F["m0"], mu)
        rows.append([mu, e, nu * e, nu * e / (MU_PA * area) * 1e3])
    r.table(["Mmax", "E[M0] [N m]", "Mdot [N m/a]", "slip [mm/a]"], rows, [".1f", ".3e", ".3e", ".2f"])
    c.publish(trunc_slip_mm=slip * 1e3, trunc_emo=e_m0, trunc_mdot=mdot,
              trunc_share7=1 - float(np.interp(7.0, mm, cum)) / cum[-1])
    xs = np.arange(F["m0"], F["mu"] + 0.21, 0.05)
    dd = F["mu"] - F["m0"]
    rows = []
    for x in xs:
        u = math.exp(-beta * (x - F["m0"]))
        t_ = max(0.0, (u - math.exp(-beta * dd)) / (1 - math.exp(-beta * dd))) if x <= F["mu"] else 0.0
        rows.append([x, u, t_])
    write_csv(c.csv("trunc"), ["M", "untrunc", "trunc"], rows)
    r.save(c.out("l_trunc"))


if __name__ == "__main__":
    main()
