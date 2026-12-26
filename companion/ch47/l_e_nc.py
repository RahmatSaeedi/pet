"""Lesson e-nc: N_c from N_q by the cohesion shift; the phi -> 0 limit; undrained clay."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
r = Report()
r.line("  phi    Nq        Nc = (Nq-1)cot(phi)   Nc/Nq")
for phi in (0.001, 0.1, 5, 10, 20, 24, 30, 40):
    nc = m.nc_prandtl(phi) if phi >= 1e-9 else math.pi + 2
    nq = m.nq_prandtl(phi)
    r.line(f"  {phi:6.3f}  {nq:8.4f}  {(nq - 1) / math.tan(math.radians(phi)):14.6f}   {nc / nq:8.4f}")
r.kv("pi + 2", math.pi + 2.0, ".6f")
r.line()
# cohesion shift check: qu from (q + c cot) Nq - c cot
phi, cc, q = 24.0, 5.0, 10.0
nq = m.nq_prandtl(phi)
shift = cc / math.tan(math.radians(phi))
r.kv("shift c cot(phi) for c'=5, phi'=24", shift, ".4f", "kPa")
r.kv("qu = (q + shift) Nq - shift", (q + shift) * nq - shift, ".4f", "kPa")
r.kv("qu = c Nc + q Nq", cc * m.nc_prandtl(phi) + q * nq, ".4f", "kPa")
r.line()
cu = L["cu_clay_kPa"]
r.kv("undrained strip on clay: qu = (pi+2) cu", (math.pi + 2) * cu, ".3f", "kPa")
r.kv("same with surcharge q = 17.3 kPa added", (math.pi + 2) * cu + 17.312, ".3f", "kPa")
r.kv("Terzaghi-type drained c'Nc (24 deg, c'=5), B -> 0", 5.0 * m.nc_prandtl(24.0), ".3f", "kPa")
r.kv("Nc(24)", m.nc_prandtl(24.0), ".4f")
r.kv("Nc at 0 deg over Nc at 24 deg", (math.pi + 2) / m.nc_prandtl(24.0), ".4f")
r.save(c.out("l_e_nc"))
c.publish(Nc0=math.pi + 2.0, Nc24=m.nc_prandtl(24.0), Nc30=m.nc_prandtl(30.0), Nc20=m.nc_prandtl(20.0), qu_clay_undrained=(math.pi + 2) * cu,
          shift24=shift, Nq24=nq)
