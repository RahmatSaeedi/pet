r"""Lessons h1-h3 and i1-i2: installation geometry and masses, access dose after shutdown and the
collective dose of a replacement task, and the decommissioning-relevant volumes."""
import math

import common as c
import model as m

r = c.Report()
HOUR, DAY, YR = 3600.0, 86400.0, 365.25 * 86400.0
# ------------------------------------------------------------ installation
# [start: install]
body = c.PLAN["body_dims_m"]
door = c.PLAN["door_clear_m"]
hatch = c.INS["hatch_m"]
interior = [float(x) for x in c.VAULT["interior_m"]]
r.kv("cyclotron body dimensions", "x".join(f"{x:g}" for x in body), "", "m")
r.kv("door clear opening", "x".join(f"{x:g}" for x in door), "", "m")
r.kv("whole body through the door?",
     int(m.fits_through(door[0], door[1], body)), ".0f")
r.kv("whole body through the roof hatch?",
     int(m.fits_through(hatch[0], hatch[1], body)), ".0f")
r.kv("body mass (teaching)", c.PLAN["body_mass_t"], ".1f", "t")
r.kv("heaviest single lift (half yoke)", c.INS["heaviest_lift_t"], ".1f", "t")
r.kv("crane rating (teaching)", c.INS["crane_rating_t"], ".1f", "t")
r.kv("rating / heaviest lift",
     c.INS["crane_rating_t"] / c.INS["heaviest_lift_t"], ".3f")
snatch = c.ho(56, "crane.snatch_factor_2_m_min")
r.kv("snatch factor of Chapter 56 (1 + v/sqrt(g delta))", snatch, ".4f")
r.kv("rating / (heaviest lift x snatch factor)",
     c.INS["crane_rating_t"] / (c.INS["heaviest_lift_t"] * snatch), ".3f")
roof = c.STR["roof_cm"] / 100.0
n = int(c.INS["roof_blocks"])
t_wall = c.wall_cm() / 100.0
Ao = (interior[0] + 2 * t_wall) * (interior[1] + 2 * t_wall)
# one roof plug the size of the hatch plus a margin, thickness = roof
for margin in (0.0, 0.2, 0.4):
    dims = [hatch[0] + 2 * margin, hatch[1] + 2 * margin, roof]
    r.kv(f"roof plug mass, overlap margin {margin:g} m each side",
         m.block_mass_t(dims, c.CONC_RHO), ".2f", "t")
cand = [hatch[0] + 0.4, hatch[1] + 0.4, roof]
r.kv("plug with 0.2 m margin / crane rating",
     m.block_mass_t(cand, c.CONC_RHO) / c.INS["crane_rating_t"], ".3f")
# splitting the plug in n slabs lowers the lift
for k in (1, 2, 4):
    r.kv(f"plug cut into {k} equal pieces: piece mass",
         m.block_mass_t(cand, c.CONC_RHO) / k, ".2f", "t")
# the free floor left in the vault after the body
free = interior[0] * interior[1] - body[0] * body[1]
r.kv("vault floor area", interior[0] * interior[1], ".1f", "m2")
r.kv("floor left after the body", free, ".2f", "m2")
r.kv("distance from body edge to wall if centred (short side)",
     (interior[1] - body[1]) / 2, ".2f", "m")
# steering a long thin part round a right-angle corner between two corridors of
# width w (ladder problem)
w = c.PLAN["maze_width_m"]
Lmax = m.corner_max_length(w, w)
r.kv("longest zero-width rod round a corner of two corridors of width w", Lmax,
     ".4f", "m")
r.kv("  ratio to the corridor width (2 sqrt 2)", Lmax / w, ".4f")
r.kv("  same, numerical minimum over the tilt angle",
     m.corner_max_length_width(w, w, 0.0), ".4f", "m")
# ---- splitting the body: which pieces pass the door, the hatch and the corner
# (vertical = longest side)
r.line()
Wcor = float(c.PLAN["maze_width_m"])
rowsP = []
for label, ax in (("whole", None), ("half/1.6", 2), ("half/2.0", 0),
                  ("half/2.2", 1),
                  ("quarter", (2, 0))):
    dims = list(body)
    for a_ in (() if ax is None else (ax if isinstance(ax, tuple) else (ax,))):
        dims[a_] = dims[a_] / 2.0
    mass = c.PLAN["body_mass_t"] * (
        1.0 if ax is None else (0.5 if not isinstance(ax, tuple) else 0.25))
    srt = sorted(dims)
    vert = srt[2]
    plan_b, plan_L = srt[0], srt[1]
    # 0: too wide to enter
    lmax = m.corner_max_length_width(Wcor, Wcor,
                                     plan_b) if plan_b < Wcor else 0.0
    rowsP.append((label, "x".join(f"{d:g}" for d in srt), mass,
                  mass / c.INS["crane_rating_t"],
                  int(m.fits_through(door[0], door[1], dims)),
                  int(m.fits_through(hatch[0], hatch[1], dims)), 
                  plan_L, lmax, int(plan_b <= Wcor and plan_L <= lmax)))
r.table(["piece", "dims m", "t", "t/crane", "door", "hatch", "L m", "Lmax m",
         "turn"],
        [list(x) for x in rowsP], ["s", "s", ".2f", ".3f", ".0f", ".0f", ".2f",
                                   ".3f", ".0f"])
r.kv("corner limit, width 0.8 m, closed form 2 sqrt2 w - 2b",
     2 * math.sqrt(2) * Wcor - 2 * 0.8, ".4f", "m")
r.kv("  numerical minimum", m.corner_max_length_width(Wcor, Wcor, 0.8), ".4f",
     "m")
for bb in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
    r.kv(f"corner limit, part width {bb:g} m",
         m.corner_max_length_width(Wcor, Wcor, bb), ".3f", "m")
# asymmetric corridors, b = 0: tilt angle of the critical position tan^3 =
# w1/w2
w1_, w2_ = 1.2, 2.0
r.kv("corridors 1.2 and 2.0: ladder closed form",
     m.corner_max_length(w1_, w2_), ".4f", "m")
r.kv("  numerical minimum", m.corner_max_length_width(w1_, w2_, 0.0), ".4f",
     "m")
# [end: install]
r.save(c.out("l_install"))
r = c.Report()
# ------------------------------------------------------------ access after
# shutdown
# [start: maint]
shares = dict(c.MNT["share"])
lams = {k: c.lam_half(k) for k in shares}
r0 = c.MNT["contact_rate_uSv_h_at_EOB"]
ref = c.MNT["reference_rate_uSv_h"]
r.kv("sum of shares", sum(shares.values()), ".4f")
for k in shares:
    hl = math.log(2) / lams[k] / DAY
    r.kv(f"half-life {k}", hl, ".4f", "d")
r.kv("contact rate at shutdown (teaching)", r0, ".0f", "uSv/h")
r.kv("reference rate to start work (teaching, not a limit)", ref, ".0f",
     "uSv/h")
rowsT = []
for t_d in (0.0, 0.25, 1.0, 3.0, 7.0, 14.0, 30.0, 90.0, 180.0, 365.0):
    rowsT.append((t_d, m.mix_rate(t_d * DAY, shares, lams, r0)))
r.table(["days after", "rate uSv/h"], [list(x) for x in rowsT], [".2f", ".2f"])
tref = m.time_to_rate(ref, shares, lams, r0)
r.kv("time to fall to the reference rate", tref / DAY, ".2f", "d")
# the tail: which nuclide holds the rate at 1 y
t1 = 365.0 * DAY
for k in shares:
    r.kv(f"share of the rate at 1 y: {k}",
         shares[k] * math.exp(-lams[k] * t1) * r0
         / m.mix_rate(t1, shares, lams, r0), ".4f")
r.line()
crew, tmin, df = (int(c.MNT["crew"]), c.MNT["task_min"],
                 c.MNT["distance_factor"])
rowsD = []
for t_d in (1.0, 3.0, 7.0, 14.0, 30.0, 90.0):
    dose = m.task_dose_uSv(t_d * DAY, tmin * 60.0, shares, lams, r0, crew, df)
    rowsD.append((t_d, dose, dose / crew))
r.table(["wait d", "collective uSv", "per person uSv"],
        [list(x) for x in rowsD], [".0f", ".2f", ".2f"])
# marginal return of waiting: dose saved per extra day at each wait
for t_d in (3.0, 7.0, 30.0):
    d0 = m.task_dose_uSv(t_d * DAY, tmin * 60.0, shares, lams, r0, crew, df)
    d1 = m.task_dose_uSv((t_d + 1) * DAY, tmin * 60.0, shares, lams, r0, crew,
                         df)
    r.kv(f"dose saved by waiting one more day from {t_d:g} d", d0 - d1, ".3f",
         "uSv")
# a task that takes twice as long, or twice the crew
base = m.task_dose_uSv(7 * DAY, tmin * 60.0, shares, lams, r0, crew, df)
r.kv("7 d wait, baseline", base, ".3f", "uSv")
r.kv("7 d wait, task twice as long",
     m.task_dose_uSv(7 * DAY, 2 * tmin * 60.0, shares, lams, r0, crew, df),
     ".3f", "uSv")
r.kv("7 d wait, crew +1",
     m.task_dose_uSv(7 * DAY, tmin * 60.0, shares, lams, r0, crew + 1, df),
     ".3f", "uSv")
r.kv("7 d wait, distance factor halved",
     m.task_dose_uSv(7 * DAY, tmin * 60.0, shares, lams, r0, crew, df / 2),
     ".3f", "uSv")
# [end: maint]
r.save(c.out("l_maint"))
r = c.Report()
# ------------------------------------------------------------ decommissioning
# volumes
# [start: decom]
YRs = YR
lamCo, lamEu = c.lam_half("Co-60"), m.decay_const(c.EU["half_life_a"] * YR)
phi = c.ho(32, "vault.thermal_flux.room_balance")
duty = c.ACT["hours_per_year"] * 3600.0 / YR
T = c.ACT["years"] * YR
sCo = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"]
ref_c = c.DEC["reference_Bq_g"]
lam_a = c.ACT["lambda_act_cm"]
# walls + roof, m2 (floor excluded)
Aw = (2 * (interior[0] * interior[2] + interior[1] * interior[2])
      + interior[0] * interior[1])
Aact = Aw * c.DEC["area_fraction_active"]
r.kv("inner surface walls + roof", Aw, ".1f", "m2")
r.kv("active fraction (teaching)", c.DEC["area_fraction_active"], ".2f")
rowsV = []
for kind in ("ordinary", "selected"):
    aCo = m.activity_after(m.atoms_per_g(c.TRC["co_" + kind], c.AW["Co"]), sCo,
                           phi, lamCo, T, duty)
    aEu = m.activity_after(
        m.atoms_per_g(c.TRC["eu_" + kind], c.EU["atomic_weight"],
                      c.EU["abundance_Eu151"]),
        c.EU["sigma_b"], phi, lamEu, T, duty)
    for t_wait in (0.0, 5.0, 10.0, 30.0):
        aC2 = aCo * math.exp(-lamCo * t_wait * YR)
        aE2 = aEu * math.exp(-lamEu * t_wait * YR)
        x = max(m.removal_depth_cm(aC2, ref_c, lam_a),
                m.removal_depth_cm(aE2, ref_c, lam_a))
        vol = Aact * x / 100.0
        rowsV.append((kind, t_wait, aC2, aE2, x, vol, vol * c.CONC_RHO))
r.table(["concrete", "wait a", "Co-60 Bq/g", "Eu-152 Bq/g", "depth cm", "m3",
         "t"],
        [list(x) for x in rowsV], ["s", ".0f", ".2e", ".2e", ".1f", ".1f",
                                   ".1f"])
# which nuclide fixes the depth (ordinary, wait 0 and 30)
for t_wait in (0.0, 30.0):
    aC2 = m.activity_after(m.atoms_per_g(c.TRC["co_ordinary"], c.AW["Co"]),
                           sCo, phi, lamCo, T,
                           duty) * math.exp(-lamCo * t_wait * YR)
    aE2 = m.activity_after(
        m.atoms_per_g(c.TRC["eu_ordinary"], c.EU["atomic_weight"],
                      c.EU["abundance_Eu151"]),
        c.EU["sigma_b"], phi, lamEu, T, duty) * math.exp(-lamEu * t_wait * YR)
    r.kv(f"Eu-152 / Co-60 ratio after a {t_wait:g} a wait (ordinary)",
         aE2 / aC2, ".3f")
# layers: share of removed activity in the first layer, volume of each stage
r.line()
vol_per_cm = Aact / 100.0
for x in c.DEC["layers_cm"]:
    r.kv(f"volume of a {x:g} cm layer over the active area", vol_per_cm * x,
         ".1f", "m3")
r.kv("volume of one centimetre of the whole inner skin (active area)",
     vol_per_cm, ".2f", "m3")
r.kv("wall thickness of zone a (Chapter 34)",
     t_wall * 100, ".1f", "cm")
r.kv("removal depth / wall thickness (ordinary, no wait)",
     rowsV[0][4] / (t_wall * 100), ".4f")
# years of waiting until the removal depth reaches zero (ordinary concrete):
# the two lines x0 - Lambda lam t
aCo0 = m.activity_after(m.atoms_per_g(c.TRC["co_ordinary"], c.AW["Co"]), sCo,
                        phi, lamCo, T, duty)
aEu0 = m.activity_after(
    m.atoms_per_g(c.TRC["eu_ordinary"], c.EU["atomic_weight"],
                  c.EU["abundance_Eu151"]),
    c.EU["sigma_b"], phi, lamEu, T, duty)
for nm, a0_, lm in (("Co-60", aCo0, lamCo), ("Eu-152", aEu0, lamEu)):
    x0_ = m.removal_depth_cm(a0_, ref_c, lam_a)
    r.kv(f"{nm}: depth at the end of operation", x0_, ".2f", "cm")
    r.kv(f"  slope Lambda x lambda", lam_a * lm * YR, ".4f", "cm/a")
    r.kv(f"  years of waiting until the depth is zero",
         x0_ / (lam_a * lm * YR), ".2f", "a")
# sensitivity to the relaxation length, ordinary concrete, no wait: depth and
# volume are proportional
for lam_try in (12.0, 15.0, 18.0):
    xx = max(m.removal_depth_cm(aCo0, ref_c, lam_try),
             m.removal_depth_cm(aEu0, ref_c, lam_try))
    r.kv(f"Lambda = {lam_try:g} cm: depth, volume", xx, ".2f", "cm")
    r.kv(f"  volume over the active area", Aact * xx / 100.0, ".2f", "m3")
# SECOND hours column.  The wall (Chapter 34) uses 1000 h/a for dose, the
# activation above 500 h/a (2 h/day x 5 d/week x 50 weeks).  A is
# proportional to the duty, so the other basis is exact arithmetic: A doubles,
# x* grows by Lambda ln 2, the wait to zero by ln 2 / lambda.
r.line()
r.line("second hours column, ordinary concrete, 500 h/a against 1000 h/a")
h0 = c.ACT["hours_per_year"]


def column(h):
    aC, aE = aCo0 * h / h0, aEu0 * h / h0
    x = max(m.removal_depth_cm(aC, ref_c, lam_a),
            m.removal_depth_cm(aE, ref_c, lam_a))
    wait = m.removal_depth_cm(aE, ref_c, lam_a) / (lam_a * lamEu * YR)
    vol = Aact * x / 100.0
    return [h, aC, aE, x, vol, vol * c.CONC_RHO, wait]


cols = [column(h) for h in (500.0, 1000.0)]
r.table(["h/a", "Co Bq/g", "Eu Bq/g", "x* cm", "m3", "t", "wait a"], cols,
        [".0f", ".2f", ".2f", ".2f", ".2f", ".1f", ".2f"])
x5, x10 = cols[0][3], cols[1][3]
r.kv("depth change from doubling the hours", x10 - x5, ".2f", "cm")
r.kv("concrete to remove, 1000 h/a over 500 h/a", x10 / x5, ".3f")
# THE CHAPTER'S RULE since 2026-12-24: the nuclides count together (sum of the ratios to the reference).  Everything above
# treats each nuclide alone and is kept only because Chapter 71 reads lines of it.
r.line()
r.line("SUM RULE (Co-60 and Eu-152 together; this is the published depth), 500 h/a, by flux")


def sum_wait(scale):
    f = lambda t: scale * (aCo0 * math.exp(-lamCo * t * YR) + aEu0 * math.exp(-lamEu * t * YR)) / ref_c - 1.0
    lo, hi = 0.0, 200.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo


for scale in (1.0, 2.0):
    xs = lam_a * math.log(scale * (aCo0 + aEu0) / ref_c)
    r.kv(f"sum rule, flux x {scale:g}: depth at the end of operation", xs, ".2f", "cm")
    r.kv(f"sum rule, flux x {scale:g}: mass over the active area", Aact * xs / 100.0 * c.CONC_RHO, ".1f", "t")
    r.kv(f"sum rule, flux x {scale:g}: years of waiting to zero", sum_wait(scale), ".2f", "a")
# [end: decom]
r.save(c.out("l_decom"))
