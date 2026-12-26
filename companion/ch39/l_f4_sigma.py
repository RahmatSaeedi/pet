"""Lesson f4: sigma_y and sigma_z of the open-country formulas, a second route
(the log-quadratic fit of the first draft, tag c), sampling time, roughness."""
import math

import common as c
from common import Report, m

oc = c.reg("dispersion_briggs.open_country")
fit = c.sigma_coeffs()
xs = [100.0, 300.0, 1000.0, 2000.0, 5000.0, 10000.0]
r = Report()
for j, name in ((0, "sigma_y"), (1, "sigma_z")):
    r.line(f"{name} (m), open country")
    r.table(["class"] + [f"{int(x)} m" for x in xs],
            [[k] + [float(m.briggs_sigma(oc[k], x)[j]) for x in xs] for k in "ABCDEF"], ["s"] + [".3g"] * 6)
    r.line()
    r.line(f"{name}: log-quadratic fit / open-country formula")
    r.table(["class"] + [f"{int(x)} m" for x in xs],
            [[k] + [float(m.sigma_fit(fit[k], x, "yz"[j])) / float(m.briggs_sigma(oc[k], x)[j]) for x in xs]
             for k in "ABCDEF"], ["s"] + [".2f"] * 6)
    r.line()
ur = c.reg("dispersion_briggs.urban_D")
r.line("class D over a city / over open country")
r.table(["x m", "sigma_y", "sigma_z", "ratio y", "ratio z"],
        [[x, *(float(v) for v in m.briggs_sigma(ur, x)),
          *(float(a / b) for a, b in zip(m.briggs_sigma(ur, x), m.briggs_sigma(oc["D"], x)))] for x in xs],
        ["g", ".1f", ".1f", ".2f", ".2f"])
p = c.reg("dispersion_briggs.sampling_time_exponent")
r.kv("sigma_y, one hour / ten minutes", 6.0 ** p, ".3f")
sy, sz = (float(v) for v in m.briggs_sigma(oc["D"], 1000.0))
sy2, sz2 = (float(v) for v in m.briggs_sigma(oc["D"], 100.0))
r.kv("class D slope of ln sigma_z, 100 m to 1 km", math.log(sz / sz2) / math.log(10), ".3f")
a, b = (float(m.briggs_sigma(oc["D"], x)[1]) for x in (1000.0, 10000.0))
r.kv("class D slope of ln sigma_z, 1 to 10 km", math.log10(b / a), ".3f")
r.line()
r.line("wind at 30 m and 34 m / wind at 10 m")
ex = c.reg("stability.wind_profile_exponent")
r.table(["class", "exponent", "30 m", "34 m"], [[k, ex[k], 3 ** ex[k], 3.4 ** ex[k]] for k in "ABCDEF"],
        ["s", ".2f", ".3f", ".3f"])
c.save(r, "l_f4_sigma")
