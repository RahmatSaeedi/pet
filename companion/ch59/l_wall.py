r"""Lessons on the source, the wall, the box and the maze.  The wall function and its inputs are Chapter 34's; the wall of the
chapter stands on the whole water target.  Chapter 32's main reaction alone is the comparison."""
import math

import common as c
import model as m

r = c.Report()
V = {}
S = c.SRC34
LAM, HRS = S["lambda_cm"], float(S["beam_hours_per_year"])
roof, slab = c.STR["roof_cm"] / 100.0, c.STR["floor_slab_cm"] / 100.0

# ---- the two sources
r.kv("protons per second, both beams", c.PPS, ".4e", "1/s")
r.kv("whole water target, both targets (Chapter 34)", c.Q_WALL, ".4e", "1/s")
r.kv("main reaction only, both targets (Chapter 32)", c.S_MAIN, ".4e", "1/s")
r.kv("ratio", c.Q_WALL / c.S_MAIN, ".3f")
tA, tB = c.wall_cm(), c.wall_cm(goal=c.GOAL_B)
tM, tMB = c.wall_cm(Q=c.S_MAIN), c.wall_cm(Q=c.S_MAIN, goal=c.GOAL_B)
t5 = c.wall_cm(hours=HRS / 2)
for k, x in (("wall a", tA), ("wall b", tB), ("wall a, main reaction only", tM), ("wall b, main reaction only", tMB),
             ("wall a, half the beam hours", t5)):
    r.kv(k, x, ".2f", "cm")
V.update(tA=tA, tB=tB, tM=tM, t5=t5, Q=c.Q_WALL, S=c.S_MAIN)

# ---- the logarithm
r.line()
le = c.lam_eff(tA)
V["lam_eff"] = le
r.kv("lam_eff = lam / (1 + 2 lam / r)", le, ".3f", "cm")
for f in (0.25, 0.5, 2.0, 4.0, 10.0):
    ex = c.wall_cm(Q=f * c.Q_WALL) - tA
    V[f"dt.{f:g}"] = ex
    r.kv(f"source x {f:g}: exact, lam_eff ln", f"{ex:.2f}, {le * math.log(f):.2f}", "", "cm")
for la in (12.6, 13.0, 15.0, 15.4, 16.8):
    t = c.wall_cm(lam=la)
    dose = math.exp(tA * (1.0 / LAM - 1.0 / la))
    V[f"lam.{la:g}"] = [t - tA, dose]
    r.kv(f"lam {la} cm: wall change; dose factor of the wall as built", f"{t - tA:.2f}; {dose:.2f}", "", "")
r.kv("no wall, dose rate at the observer", c.M34.vault_dose_rate_mSv_h(c.Q_WALL, S["h_pSv_cm2"], S["r_in_m"], 0.0, LAM), ".1f", "mSv/h")

# ---- the box
r.line()


def box(t_cm):
    t = t_cm / 100.0
    v = m.concrete_volume(c.INTERIOR, t, roof, slab)
    A, B, H = m.outer_dims(c.INTERIOR, t, roof, slab)
    mass = v * c.CONC_RHO
    return dict(A=A, B=B, H=H, plan=A * B, vol=v, mass=mass, p=m.floor_pressure_kPa(mass + c.PLAN["body_mass_t"], A * B))


for nm, t in (("a", tA), ("a.main", tM), ("a.500h", t5), ("b", tB), ("a.plus10", tA + 10.0)):
    b = box(t)
    V["box." + nm] = b
    r.kv(f"box {nm}", ", ".join(f"{k} {x:.2f}" for k, x in b.items()), "", "")
b0 = V["box.a"]
r.kv("inner floor / outer plan", c.INTERIOR[0] * c.INTERIOR[1] / b0["plan"], ".4f")
r.kv("+10 cm of wall, volume", V["box.a.plus10"]["vol"] - b0["vol"], ".2f", "m3")
r.kv("hours x 2: volume", b0["vol"] - V["box.a.500h"]["vol"], ".2f", "m3")
wall_only = (b0["A"] * b0["B"] - c.INTERIOR[0] * c.INTERIOR[1]) * c.INTERIOR[2]
V["vol.walls"] = wall_only
V["vol.roof"], V["vol.slab"] = b0["plan"] * roof, b0["plan"] * slab
r.kv("walls / roof / slab", f"{wall_only:.1f} / {V['vol.roof']:.1f} / {V['vol.slab']:.1f}", "", "m3")

# ---- the maze: every reflection is alpha A / (pi l^2), alpha the TOTAL dose albedo of Chapter 34 (cosine law)
r.line()
mz = c.MAZE34
aA = mz["albedo_per_leg"] * mz["mouth_area_m2"] / math.pi


def maze(legs):
    f = aA / mz["r_target_to_mouth_m"] ** 2
    for L in legs:
        f *= aA / L ** 2
    return f


for legs in ([3.0, 4.0], [3.0, 4.0, 4.0], [6.0, 4.0]):
    f = maze(legs)
    V["maze." + "+".join(f"{x:g}" for x in legs)] = f
    r.kv(f"maze legs {legs}", f"{f:.3e}, decades {-math.log10(f):.2f}, corridor {c.PLAN['maze_width_m'] * sum(legs):.1f} m2", "", "")
t = tA / 100.0
w = c.PLAN["maze_width_m"]
V["maze.plan"] = (mz["leg1_m"] + t) * (w + 2 * t) + (mz["leg2_m"] + t) * (w + 2 * t)
r.kv("rough plan of the two legs with their own walls as thick as the vault's", V["maze.plan"], ".1f", "m2")

# ---- vault and self-shielded machine: the same point (2 m), the same goal, the same hours
r.line()
leak, rp = c.SELF34["leak_uSv_per_h_at_1m"], c.SELF34["r_to_point_m"]
fp = [float(x) for x in c.SELF["footprint_m"]]
cl = c.SELF["service_clearance_m"]
for h in (HRS / 2, HRS):
    a = leak / rp ** 2 * h * 1e-3
    V[f"self.{h:g}"] = a
    V[f"self.extra.{h:g}"] = LAM * math.log(a / c.GOAL_A) if a > c.GOAL_A else 0.0
    r.kv(f"self-shielded, {h:g} h: dose at the point; concrete to the goal", f"{a:.3f} mSv/a; {V[f'self.extra.{h:g}']:.2f} cm", "", "")
V["self.plan"] = (fp[0] + 2 * cl) * (fp[1] + 2 * cl)
V["self.p"] = m.floor_pressure_kPa(c.SELF["mass_t"], fp[0] * fp[1])
r.kv("self-shielded plan with clearance", V["self.plan"], ".2f", "m2")
r.kv("self-shielded floor pressure under the footprint", V["self.p"], ".1f", "kPa")
V["self.p_iaea"] = [m.floor_pressure_kPa(x, fp[0] * fp[1]) for x in (100.0, 125.0)]
r.kv("same footprint with 100 and 125 t (IAEA: machine 15-25 t plus shield 85-100 t)", str([round(x, 1) for x in V["self.p_iaea"]]), "", "kPa")

# ---- a loss of beam on a collimator nearer to the wall
r.line()
BL = c.A("beamline")


def near(f, d):
    """Dose behind the wall from a loss f at distance d (m), relative to both targets at r_in."""
    return f * ((c.R_OBS + t) / (d + 0.3 + t)) ** 2


for f in (0.01, 0.05, 0.20):
    x = near(f, BL["loss_point_to_wall_m"])
    V[f"loss.{f:g}"] = [x, le * math.log(1 + x)]
    r.kv(f"loss {f:g} at {BL['loss_point_to_wall_m']} m: dose ratio; wall", f"{x:.4f}; {le * math.log(1 + x):.2f} cm", "", "")
V["loss.gain"] = near(1.0, BL["loss_point_to_wall_m"])
V["loss.gain_nowall"] = (c.R_OBS / (BL["loss_point_to_wall_m"] + 0.3)) ** 2
V["loss.src"] = 0.01 * c.Q_WALL
r.kv("distance gain at 1 m behind the wall; without a wall", f"{V['loss.gain']:.3f}; {V['loss.gain_nowall']:.3f}", "", "")
r.kv("source of a 1 % loss (yield of the water target)", V["loss.src"], ".3e", "1/s")
# targets on opposite sides of the body
D = float(c.PLAN["body_dims_m"][0])


def opp(tt):
    a = c.M34.vault_dose_rate_mSv_h(c.Q_WALL / 2, S["h_pSv_cm2"], S["r_in_m"], tt, LAM)
    b = c.M34.vault_dose_rate_mSv_h(c.Q_WALL / 2, S["h_pSv_cm2"], S["r_in_m"] + D, tt, LAM)
    return (a + b) * HRS


lo, hi = 0.0, 1000.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if opp(mid) > c.GOAL_A else (lo, mid)
V["opposite"] = 0.5 * (lo + hi)
r.kv("near wall with the targets on opposite sides", V["opposite"], ".2f", "cm")
r.save(c.out("l_wall"))
c.save_values("wall", V)
with open(c.os.path.join(c.ROOT, "diagrams", "data", "ch59-wall.csv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("f,t\n")
    for i in range(61):
        f = 10 ** (-1 + 2 * i / 60)
        fh.write(f"{f:.5g},{c.wall_cm(Q=f * c.Q_WALL):.3f}\n")
