r"""Lessons e1-e3: the transfer line.  The plug of F-18 solution sitting in a narrow tube is a line source.
Activity and chamber volume come from Chapters 28/29; the air-kerma constant from Chapter 32; mu AND the
buildup parameters of concrete from Chapter 33 (one producer)."""
import math

import numpy as np

import common as c
import model as m

r = c.Report()
EOB = c.ho(29, "liquid.F18.EOB_at_run") * 1e3                # MBq
d_ch, l_ch = c.CHAMBER["diameter_mm"] / 10.0, c.CHAMBER["length_mm"] / 10.0
V_ch = math.pi / 4 * d_ch ** 2 * l_ch                         # cm3
id_cm = c.TL["id_mm"] / 10.0
A_bore = math.pi / 4 * id_cm ** 2                             # cm2
# cm3 per metre of tube
per_m = A_bore * 100.0
ell = V_ch / per_m                                             # m, plug length
a_L = EOB / ell                                                # MBq/m
gF = c.ho(32, "gammaK.F-18")
r.kv("EOB activity in the target (Chapter 29 key)", EOB / 1e3, ".2f", "GBq")
r.kv("target chamber volume (Chapter 29 register)", V_ch, ".4f", "cm3")
r.kv("concentration", EOB / V_ch / 1e3, ".3f", "GBq/cm3")
r.kv("tube volume per metre", per_m, ".4f", "cm3/m")
r.kv("plug length", ell, ".3f", "m")
r.kv("activity per metre of plug", a_L / 1e3, ".3f", "GBq/m")
r.kv("air-kerma constant F-18 (Chapter 32 key)", gF, ".6f", "uGy m2/(MBq h)")
# [start: bare]
r.line()
r.line("bare plug, perpendicular distance a from its midpoint")
rows = []
for a in c.TL["obs_m"]:
    ex = m.line_dose_rate(gF, a_L, ell, a)
    num = m.line_dose_numeric(gF, a_L, ell, a)
    pt = m.point_limit(gF, EOB, a)
    inf = m.infinite_line_limit(gF, a_L, a)
    rows.append((a, ex, num, pt, inf))
r.table(["a m", "exact mGy/h", "numeric", "point", "infinite"],
        [[x[0], x[1] / 1e3, x[2] / 1e3, x[3] / 1e3,
          x[4] / 1e3] for x in rows], [".1f", ".4f", ".4f", ".4f", ".4f"])
for a in c.TL["obs_m"]:
    r.kv(f"  point-limit over exact at a = {a}",
         m.point_limit(gF, EOB, a) / m.line_dose_rate(gF, a_L, ell, a), ".4f")
# a bend or a long plug: an infinite line raises the rate
r.kv("bare rate at 0.5 m if the plug were 3x longer, same per metre",
     m.line_dose_rate(gF, a_L, 3 * ell, 0.5) / 1e3, ".4f", "mGy/h")
# same activity and chamber, different bore: the plug stretches or shrinks
r.line()
rowsB = []
for idm in (0.5, 1.0, 2.0, 3.0):
    Ab = math.pi / 4 * (idm / 10.0) ** 2
    lg = V_ch / (Ab * 100.0)
    aL = EOB / lg
    rowsB.append((idm, lg, aL / 1e3, m.line_dose_rate(gF, aL, lg, 0.5) / 1e3,
                  m.point_limit(gF, EOB, 0.5) / 1e3))
r.table(["ID mm", "plug m", "GBq/m", "mGy/h at 0.5 m", "point mGy/h"],
        [list(x) for x in rowsB], [".1f", ".3f", ".2f", ".3f", ".3f"])
# observer opposite the END of the plug instead of its midpoint (one-sided
# arctan)
r.line()
for a_end in (0.5, 1.0):
    k_end = gF * a_L * math.atan(ell / a_end) / a_end
    r.kv(f"observer opposite the plug end, a = {a_end:g} m", k_end / 1e3,
         ".4f", "mGy/h")
    r.kv("  ratio to the midpoint value",
         k_end / m.line_dose_rate(gF, a_L, ell, a_end), ".4f")
# [end: bare]
# crossover distance where point and line agree within 5 %
for a in (2.0, 5.0, 10.0, 20.0):
    r.kv(f"point-limit / exact at a = {a:g} m",
         m.point_limit(gF, EOB, a) / m.line_dose_rate(gF, a_L, ell, a), ".5f")
# closed-form half-angle table
r.kv("angle subtended at a = 0.5 m, 2 arctan(ell/2a)",
     2 * math.atan(ell / 1.0), ".4f", "rad")
r.line()
# decay in transit and the plug passing a point
r.kv("F-18 half-life (book data)", math.log(2) / c.lam_half("F-18") / 60,
     ".3f", "min")
# m/s teaching transport speed (stated in lesson)
v = 1.0
r.kv("transit time of the plug over the line at 1 m/s", c.TL["length_m"] / v,
     ".1f", "s")
r.kv("decay over that transit",
     1 - math.exp(-c.lam_half("F-18") * c.TL["length_m"] / v), ".5f")
r.save(c.out("l_line"))
r = c.Report()
# [start: cover]
# shielded: same producer for mu and buildup
pr, mu = c.concrete_gp()
r.line()
r.kv("mu concrete 0.511 MeV, no coherent (Chapter 33 key)", mu, ".5f", "1/cm")
r.kv("buildup at 0.5 MeV (Chapter 33) at 1 mfp via G-P", float(c.bfun(1.0)),
     ".4f")
r.kv("  Chapter 33 published at 1 mfp",
     c.ho(33, "buildup.concrete.0p5MeV.at_1mfp"), ".4f")
r.kv("buildup at 10 mfp via G-P", float(c.bfun(10.0)), ".3f")
r.kv("  Chapter 33 published at 10 mfp",
     c.ho(33, "buildup.concrete.0p5MeV.at_10mfp"), ".3f")
a_sh = 0.5
bare = m.line_dose_rate(gF, a_L, ell, a_sh)
rowsS = []
for x in c.TL["cover_cm"]:
    sl = m.line_dose_shielded(gF, a_L, ell, a_sh, mu, x, c.bfun,
                              slant=True) if x > 0 else bare
    pp = m.line_dose_shielded(gF, a_L, ell, a_sh, mu, x, c.bfun,
                              slant=False) if x > 0 else bare
    narrow = bare * math.exp(-mu * x)
    rowsS.append((x, mu * x, sl / 1e3, pp / 1e3, narrow / 1e3, sl / bare))
r.table(["cover cm", "mfp", "slant mGy/h", "perp", "narrow", "T slant"],
        [list(x) for x in rowsS], [".0f", ".3f", ".4e", ".4e", ".4e", ".4e"])
# thickness to reach a stated reduction (classroom target 1e-3 of bare) by
# bisection on the slant integral
def thick_for(red, slant=True):
    lo, hi = 0.0, 200.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        t = m.line_dose_shielded(gF, a_L, ell, a_sh, mu, mid, c.bfun, n=600,
                                 slant=slant) / bare
        if t > red:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
for red in (1e-2, 1e-3):
    r.kv(f"cover for reduction {red:g}, slant integral", thick_for(red), ".2f",
         "cm")
    r.kv(f"cover for reduction {red:g}, narrow beam only",
         math.log(1 / red) / mu, ".2f", "cm")
# looseness of the infinite-medium buildup for a slab cover: Chapter 33's own
# slab Monte Carlo at 0.5 MeV
r.line()
NH = 400000
med = c.M33.make_medium("concrete")
slab = c.M33.slab_buildup(med, 0.5, [2.0, 4.0, 6.0], n_hist=NH)
r.kv("slab Monte Carlo histories (Chapter 33 function, 0.5 MeV)", NH, ".0f")
for x, b, se in zip([2.0, 4.0, 6.0], slab["B"], slab["se"]):
    bp = float(c.bfun(x))
    r.kv(f"B slab at {x:.0f} mfp (se {se/b*100:.2f} %)", float(b), ".3f")
    r.kv(f"  B point (G-P, same producer) at {x:.0f} mfp", bp, ".3f")
    r.kv(f"  point / slab", bp / float(b), ".3f")
# two more depths, 8 and 10 mfp, from a SEPARATE run with five times the
# histories (the slab MC is noisier the deeper it goes).  The ratio
# B_pt / B_slab had been frozen at its 6 mfp value; now it is measured.
NH2 = 2000000
slab2 = c.M33.slab_buildup(med, 0.5, [8.0, 10.0], n_hist=NH2)
r.line()
r.kv("second slab run (8 and 10 mfp), histories", NH2, ".0f")
for x, b, se in zip([8.0, 10.0], slab2["B"], slab2["se"]):
    bp = float(c.bfun(x))
    r.kv(f"B slab at {x:.0f} mfp (se {se/b*100:.2f} %)", float(b), ".3f")
    r.kv(f"  B point (G-P, same producer) at {x:.0f} mfp", bp, ".3f")
    r.kv(f"  point / slab", bp / float(b), ".3f")
# cover thickness with a slab-corrected buildup: B_pt(X) divided by the MC
# ratio, linear in X between the measured depths.  Two versions: flat
# beyond 6 mfp (the first draft) and measured out to 10 mfp.
mf = [2.0, 4.0, 6.0, 8.0, 10.0]
rr = [float(c.bfun(x)) / float(b) for x, b in zip(mf[:3], slab["B"])]
rr += [float(c.bfun(x)) / float(b) for x, b in zip(mf[3:], slab2["B"])]


def thick_slab(red, n_ratio):
    xs = np.array([0.0] + mf[:n_ratio])
    rat = np.array([1.0] + rr[:n_ratio])

    def b_slab(X):
        return float(c.bfun(X)) / float(np.interp(X, xs, rat))
    lo, hi = 0.0, 200.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        t = m.line_dose_shielded(gF, a_L, ell, a_sh, mu, mid, b_slab, n=600,
                                 slant=True) / bare
        if t > red:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


r.line()
for red in (1e-2, 1e-3):
    r.kv(f"cover for reduction {red:g}, ratio flat beyond 6 mfp",
         thick_slab(red, 3), ".2f", "cm")
    r.kv(f"cover for reduction {red:g}, ratio measured to 10 mfp",
         thick_slab(red, 5), ".2f", "cm")
# [end: cover]
r.save(c.out("l_cover"))
V = {str(int(x)): q for x, q in zip(mf, rr)}
V["bslab"] = [float(b) for b in list(slab["B"]) + list(slab2["B"])]
V.update(ell=ell, aL=a_L, bare={str(a): m.line_dose_rate(gF, a_L, ell, a) for a in c.TL["obs_m"]},
         point={str(a): m.point_limit(gF, EOB, a) for a in c.TL["obs_m"]},
         need={"narrow": math.log(100.0) / mu, "infinite": thick_for(1e-2), "slab": thick_slab(1e-2, 5), "slab3": thick_slab(1e-3, 5), "infinite3": thick_for(1e-3),
               "straight": thick_for(1e-2, slant=False)})
# the plug runs past a person at speed v: the whole passage gives Gamma A pi / (a v), whatever the length of the plug
V["pass"] = {str(a): gF * EOB * math.pi / (a * 1.0) / 3600.0 for a in c.TL["obs_m"]}
c.save_values("line", V)
print("one passage at 1 m/s, uGy:", V["pass"])
