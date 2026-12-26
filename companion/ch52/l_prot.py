"""Lesson d-switch: inverse-time overcurrent curves and selectivity margin."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
Is_dn, tms_dn = 200.0, 0.10      # downstream relay: pickup A, time multiplier
Is_up, tms_up = 400.0, 0.30
rows = []
for I in (600.0, 1000.0, 2000.0, 5000.0, 10000.0, 34800.0):
    t_dn = m.iec_inverse_time(I / Is_dn, tms_dn)
    t_up = m.iec_inverse_time(I / Is_up, tms_up)
    rows.append([I, t_dn, t_up, t_up - t_dn])
# [end: solve]
r.table(["fault A", "t_down s", "t_up s", "margin s"], rows,
        [".0f", ".3f", ".3f", ".3f"])
r.line()
r.kv("I2t of the lower relay, 5000 A against 1000 A", rows[3][0] ** 2 * rows[3][1] / (rows[1][0] ** 2 * rows[1][1]), ".1f")
for I in (3710.0, 2410.0, 1910.0):
    r.kv(f"lower relay at {I:.0f} A", m.iec_inverse_time(I / Is_dn, tms_dn), ".3f", "s")
r.kv("time at 2 x pickup, tms 1", m.iec_inverse_time(2.0, 1.0), ".3f", "s")
r.kv("time at 10 x pickup, tms 1", m.iec_inverse_time(10.0, 1.0), ".3f", "s")
r.save(c.out("l_prot"))
