"""WE 53-1: SRSS combination of seven uncertainty terms for an INVENTED variable
(arbitrary units). Method only; no facility value (A-1043, tag c)."""
import math

import common as c
import model as m
from homayoun.report import Report

S = c.SP
r = Report()
# [start: solve]
terms = [S["ref_accuracy_2s"], S["calibration_2s"],
         S["drift_2s_at_ref_interval"], S["temperature_2s"],
         S["process_2s"], S["rack_2s"], S["as_left_2s"]]
srss = m.srss(terms)
lin = sum(terms)
csa = srss + S["bias_known"]
rd = S["ramp_au_per_s"] * sum(c.RESP.values())
trip = S["al_au"] - csa - rd
window = trip - S["normal_max_au"]
# [end: solve]
r.kv("sum of squares", sum(t * t for t in terms), ".4f")
r.kv("SRSS (2 sigma)", srss, ".4f", "a.u.")
r.kv("linear sum", lin, ".4f", "a.u.")
r.kv("linear / SRSS", lin / srss, ".4f")
r.kv("CSA = SRSS + known bias", csa, ".4f", "a.u.")
r.kv("dynamic allowance r D", rd, ".4f", "a.u.")
r.kv("level = AL - CSA - r D", trip, ".4f", "a.u.")
r.kv("window to normal maximum", window, ".4f", "a.u.")
r.kv("window if terms were added linearly", S["al_au"] - lin - S["bias_known"] - rd - S["normal_max_au"], ".4f", "a.u.")
r.kv("largest term share of the squares", max(t * t for t in terms) / sum(t * t for t in terms), ".4f")
q2 = 2.82
r.kv("drift halved: sum of squares, root", "%.2f, %.3f" % (q2 - 0.75, math.sqrt(q2 - 0.75)))
r.kv("  gain in level", math.sqrt(q2) - math.sqrt(q2 - 0.75), ".3f")
r.kv("temperature and setting halved: root", math.sqrt(q2 - 0.24), ".3f")
r.kv("  gain in level", math.sqrt(q2) - math.sqrt(q2 - 0.24), ".3f")
r.kv("accuracy and calibration dependent: root", math.sqrt(q2 - 0.89 + 1.69), ".3f")
r.kv("  level", 100 - 0.3 - 0.35 - math.sqrt(q2 - 0.89 + 1.69), ".3f")
r.save(c.out("we1"))
c.publish(we1_srss=srss, we1_window=window, we1_trip=trip)
