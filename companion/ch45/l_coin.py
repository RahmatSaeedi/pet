"""Lesson c-loads: how often two load processes act together (Poisson pulses)."""
import common as c
from homayoun.report import Report

YEAR = 365.25 * 86400.0
nu_E = 1.0 / 2475.0           # Chapter 42: annual rate of the 2475-year level, read as a rate
d_E = 15.0                    # s of strong shaking (teaching value)
cases = [("long-lasting operating load", 1.0, 3.0e6),
         ("accident transient, independent", 1.0e-2, 3600.0),
         ("accident transient, 1e-3 per a", 1.0e-3, 3600.0)]
r = Report()
r.line("rate of one process nu1 and mean duration d1 of an episode")
r.kv("seismic nu_E, 1/2475 a", nu_E, ".4e", "1/a")
r.kv("strong-shaking duration d_E", d_E, ".1f", "s")
r.kv("fraction of time shaking nu d / year", nu_E * d_E / YEAR, ".3e")
r.line()
r.line("coincidences per year: nu1 nu2 (d1 + d2) / year  (independent)")
r.line("partner                          nu2 1/a   d2 s      coincid. 1/a")
rows = {}
for name, nu2, d2 in cases:
    rate = nu_E * nu2 * (d_E + d2) / YEAR if nu2 < 1.0 else nu_E * nu2 * (d_E + d2) / YEAR
    rows[name] = rate
    r.line(f"{name:<32} {nu2:8.1e} {d2:9.1e} {rate:12.3e}")
r.line()
pc = 0.1
r.kv("dependent: P(accident | earthquake)", pc, ".2f")
dep = nu_E * pc
r.kv("dependent coincidences nu_E * pc", dep, ".3e", "1/a")
ind = rows["accident transient, independent"]
r.kv("ratio dependent / independent", dep / ind, ".3e")
r.save(c.out("l_coin"))
c.publish(coin_ind=ind, coin_dep=dep, coin_ratio=dep / ind, coin_frac=nu_E * d_E / YEAR)
