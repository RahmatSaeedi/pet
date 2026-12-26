r"""Chapter 59 verification rows: two routes to one number, what the second route does differently, and whether it is
independent.  Written to expected/checks.json (read by gen_tables.py) and checks.txt."""
import json
import math
import os

import numpy as np

import common as c
import model as m

YR = c.YR_S
rows = []


def add(key, a, b, unit=""):
    rows.append(dict(key=key, a=float(a), b=float(b), unit=unit, diff=float(b) / float(a) - 1.0))


lam = c.lam_half("Ar-41")
lv = c.EXH["ach_base_per_h"] / 3600.0
P = c.ho(32, "ar41.production_rate.vault_air")


def stepped(T, dt=1.0):
    """Argon at the end of a run of T seconds, by small steps of dN = (P - k N) dt."""
    n = 0.0
    for _ in range(int(T / dt)):
        n += (P - (lam + lv) * (n + 0.5 * dt * (P - (lam + lv) * n))) * dt
    return n


# 1 the ratio of the puzzle for the argon: closed form against steps of one second
add("puzzle.argon", m.doubling((lam + lv) * 7200.0), stepped(14400.0) / stepped(7200.0))
# 2 the wall: Chapter 34's bisection against the hand iteration
t = 0.0
S = c.SRC34
for _ in range(12):
    t = S["lambda_cm"] * math.log(c.Q_WALL * S["h_pSv_cm2"] * 1e-9 * 3600.0 * S["beam_hours_per_year"]
                                  / (4 * math.pi * (c.R_OBS * 100 + t) ** 2 * c.GOAL_A))
add("wall.iter", c.wall_cm(), t, "cm")
# 3 atoms of argon: made against decayed plus carried out (steps)
T = 7200.0
n, dec, out = 0.0, 0.0, 0.0
for i in range(200000):
    p = P if i < T else 0.0
    nm = n + 0.5 * (p - (lam + lv) * n)
    dec += lam * nm
    out += lv * nm
    n += p - (lam + lv) * nm
add("air.balance", P * T, dec + out + n, "")
# 4 plug flow against 2000 tanks in a row
td = c.EXH["delay_volume_m3"] / (c.V_AIR * c.EXH["ach_base_per_h"]) * 3600.0
lamN = c.lam_half("N-13")
add("air.plug", m.survive_plug(lamN, td), m.survive_tanks(lamN, td, 2000))
# 5 mean energy of the main reaction: this chapter's spectrum against Chapter 32's key
add("neutron.mean", c.ho(32, "cyclotron.neutron_mean_energy.O18_water_target"), c.values("air")["thr"]["mean"], "MeV")
# 6 cobalt after 20 years: mean rate against a sum over every working day (l_conc.py)
v = c.values("conc")
add("conc.daily", v["co"], v["daily"][0], "Bq/g")
# 7 slow flux at the face of the wall: Chapter 32's room balance against the two-group wall fed by that room
v = v["with the slow neutrons of the room"]
add("conc.face", 1.0, v["face"])
# 8 activation under one square centimetre: one exponential of 15 cm against the two-group wall
add("conc.integral", c.ACT["lambda_act_cm"], v["integral"], "cm")
# 9 the plug of F-18: arctangent against 4000 points
EOB = c.ho(29, "liquid.F18.EOB_at_run") * 1e3
Vch = math.pi / 4 * (c.CHAMBER["diameter_mm"] / 10) ** 2 * (c.CHAMBER["length_mm"] / 10)
ell = Vch / (math.pi / 4 * (c.TL["id_mm"] / 10) ** 2 * 100)
gF = c.ho(32, "gammaK.F-18")
add("line.exact", m.line_dose_rate(gF, EOB / ell, ell, 0.5) / 1e3, m.line_dose_numeric(gF, EOB / ell, ell, 0.5, 4000) / 1e3, "mGy/h")
# 10 build-up of concrete: infinite medium against a slab of the same thickness, 4 mean free paths (a different physical case)
b = c.M33.slab_buildup(c.M33.make_medium("concrete"), 0.5, [4.0], n_hist=400000)
add("line.buildup", float(c.bfun(4.0)), float(b["B"][0]))
# 10a the cover of the line for one hundredth: slab build-up against a photon Monte Carlo of the line itself (l_photon.py)
ph = c.values("photon")["nothing under the plug"]
add("line.photon", c.values("line")["need"]["slab"], ph["x100"], "cm")
rows[-1]["se"] = ph["e100"]
# 10b nitrogen-16: the main-reaction spectrum against the published spectrum of the whole water target (l_water.py)
w = c.values("water")
add("water.spectrum", w["AfM"], w["Af"], "Bq/s")
# 11 the warm part: bisection against a scan
shares = dict(c.MNT["share"])
lams = {k: c.lam_half(k) for k in shares}
r0, ref = c.MNT["contact_rate_uSv_h_at_EOB"], c.MNT["reference_rate_uSv_h"]
ts = next(d for d in np.arange(0.0, 800.0, 0.05) if m.mix_rate(d * 86400.0, shares, lams, r0) <= ref)
add("maint.time", m.time_to_rate(ref, shares, lams, r0) / 86400.0, ts, "d")

with open(os.path.join(c.HERE, "expected", "checks.json"), "w", encoding="utf-8", newline=chr(10)) as fh:
    json.dump(rows, fh, ensure_ascii=False, indent=1)
r = c.Report()
for x in rows:
    r.line(f"{x['key']:<14} {x['a']:.6g}  {x['b']:.6g} {x['unit']:<6} {x['diff']:+.2e}")
r.save(c.out("checks"))
