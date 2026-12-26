"""Lesson c2: hydrostatic load on a pool wall.  Output: expected/l_hydro.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


def run():
    h, t, b = c.POOL["depth_m"], c.POOL["wall_thickness_m"], c.POOL["width_m"]
    rep = Report()
    rep.line("Lesson c2: hydrostatic load, water depth %.1f m, wall %.2f m" % (h, t))
    rep.line("")
    rep.line("depth z (m)   p (kPa)")
    for z in range(0, int(h) + 1):
        rep.line(f"{z:8.1f}   {m.p_hydro(z) / 1e3:9.3f}")
    F = m.force_per_width(h)
    M = m.moment_per_width(h)
    rep.line("")
    rep.kv("force per metre of wall F (kN/m)", F / 1e3, ".3f")
    rep.kv("line of action above base (m)", M / F, ".4f")
    rep.kv("base moment M (kN m/m)", M / 1e3, ".3f")
    s = m.cantilever_stress(h, t)
    rep.kv("uncracked stress 6M/t^2 (MPa)", s / 1e6, ".4f")
    rep.kv("ratio to tensile strength f_ct", s / c.FCT, ".4f")
    tmin = math.sqrt(m.g_n() * m.RHO_W * h ** 3 / c.FCT)
    rep.kv("t where 6M/t^2 = f_ct (m)", tmin, ".4f")
    rep.kv("end-wall total force, width b (MN)", F * b / 1e6, ".4f")
    rep.line("")
    rep.line("scaling: stress for depth h2 at the same wall (x 8 per doubling)")
    for h2 in (3.5, 7.0, 14.0):
        rep.line(f"  h = {h2:5.1f} m: stress {m.cantilever_stress(h2, t) / 1e6:8.4f} MPa")
    rep.line("")
    rep.line("cracked section: steel force T = M / z, z = 0.9 d, d = t - 0.1 m")
    d = t - 0.10
    z = 0.9 * d
    for ss in (100.0, 150.0, 200.0):
        As = M / z / (ss * 1e6)
        rep.line(f"  steel stress {ss:5.0f} MPa: As = {As * 1e4:7.2f} cm2 per m of wall")
    rep.save("companion/ch46/expected/l_hydro.txt")


if __name__ == "__main__":
    run()
