r"""Curves of the figures of Chapter 59 that no lesson program writes: diagrams/data/ch59-*.csv."""
import math
import os

import common as c
import model as m

D = os.path.join(c.ROOT, "diagrams", "data")


def save(name, head, rows):
    with open(os.path.join(D, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(head + "\n")
        for r in rows:
            fh.write(",".join(format(x, ".6g") for x in r) + "\n")


lam, lF = c.lam_half("Ar-41"), c.lam_half("F-18")
save("ch59-double.csv", "x,y", [(10 ** (-5 + 0.05 * i), m.doubling(10 ** (-5 + 0.05 * i))) for i in range(161)])


def run(ach, T, t):
    """Argon in the room over what the closed room would reach, at hour t of a run of T hours."""
    k = lam + ach / 3600.0
    a = lam / k * -math.expm1(-k * min(t, T) * 3600.0)
    return a * math.exp(-k * max(0.0, t - T) * 3600.0)


save("ch59-air.csv", "t,on2,on4,off2,off4", [(t / 20.0, run(3, 2, t / 20.0), run(3, 4, t / 20.0), run(0, 2, t / 20.0), run(0, 4, t / 20.0)) for t in range(0, 161)])
save("ch59-ach.csv", "n,r", [(i * 0.05, m.doubling((lam + i * 0.05 / 3600.0) * 7200.0)) for i in range(0, 121)])
save("ch59-delay.csv", "x,plug,four,mixed", [(i * 0.05, math.exp(-i * 0.05), (1 + i * 0.05 / 4) ** -4, 1 / (1 + i * 0.05)) for i in range(0, 101)])
sh = dict(c.MNT["share"])
lm = {k: c.lam_half(k) for k in sh}
r0 = c.MNT["contact_rate_uSv_h_at_EOB"]
rows = []
for i in range(0, 101):
    d = 10 ** (-1 + 0.0375 * i)
    f = {k: r0 * s * math.exp(-lm[k] * d * 86400.0) for k, s in sh.items()}
    rows.append((d, sum(f.values()), f["Co-55"] + f["Cu-64"], f["Mn-52"], f["Co-58"] + f["Co-56"], f["Mn-54"] + f["Co-60"]))
save("ch59-warm.csv", "d,all,short,week,months,years", rows)
lEu, lCo, L = m.decay_const(c.EU["half_life_a"]), c.lam_half("Co-60") * c.YR_S, c.ACT["lambda_act_cm"]
eu, co, ref = c.values("conc")["eu"], c.values("conc")["co"], c.DEC["reference_Bq_g"]
save("ch59-end.csv", "t,base,twice,most", [(t * 0.5, *[max(0.0, L * math.log(max(1e-9, f * (co * math.exp(-lCo * t * 0.5) + eu * math.exp(-lEu * t * 0.5)) / ref)))
                                               for f in (1.0, 2.0, c.PHI_ALL["model"] / c.PHI)]) for t in range(0, 71)])
# the cover over the plug: narrow beam, build-up of an infinite medium, build-up of a slab (ratios of l_line.py)
gF = c.ho(32, "gammaK.F-18")
EOB = c.ho(29, "liquid.F18.EOB_at_run") * 1e3
Vch = math.pi / 4 * (c.CHAMBER["diameter_mm"] / 10) ** 2 * (c.CHAMBER["length_mm"] / 10)
ell = Vch / (math.pi / 4 * (c.TL["id_mm"] / 10) ** 2 * 100)
pr, mu = c.concrete_gp()
import numpy as np  # noqa: E402
X, R = [0, 2, 4, 6, 8, 10], [1.0] + [c.values("line")[str(k)] for k in (2, 4, 6, 8, 10)]
bare = m.line_dose_rate(gF, EOB / ell, ell, 0.5)
rows = []
for x in range(0, 46, 3):
    f = [m.line_dose_shielded(gF, EOB / ell, ell, 0.5, mu, float(x), b, n=400) / bare
         for b in (lambda z: 1.0, c.bfun, lambda z: float(c.bfun(z)) / float(np.interp(z, X, R)))] if x else [1.0, 1.0, 1.0]
    rows.append((x, *f))
save("ch59-cover.csv", "x,narrow,infinite,slab", rows)
print("figure data written")
