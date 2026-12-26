"""Lesson sec-ch30-c-geometry: response versus height of a point source and of
the 5 mL vial (eq-ch30-geom), loss in the liquid and the container along the
3-D paths (model.container_transmission); correction factor as a ratio.

    python companion/ch30/l_c_geometry.py
"""
import lib_c as lc
import model as m
from common import Report, t30

SAVE = "companion/ch30/expected/l_c_geometry.txt"
Z_BOTTOM = 8.0     # cm, liquid bottom on the tall teaching holder
HEIGHTS = (2.0, 3.0, 4.2, 5.0, 6.0, 8.0, 10.0, 12.0)
NUCS = ["Tc-99m", "Lu-177", "Ga-68", "F-18"]


def main() -> None:
    rep = Report()
    cc = t30("container")
    rv, rs = cc["vial_radius_cm"], cc["syringe_radius_cm"]
    zc = lc.z_centre()
    g0 = lc.g_at(zc)
    rep.line("G(z0) of the point source, relative to the centre value")
    prof = [(z, lc.g_at(z)) for z in (0.0, 2.5, 4.2, 5.0, 8.0, 10.0, 12.5, 17.0, 20.0)]
    rep.table(["z0/cm", "G/cm", "G/G(c)", "K Tc pA/MBq"],
              [[z, g, g / g0, lc.k_resp("Tc-99m", g)] for z, g in prof],
              [".1f", ".4f", ".4f", ".4f"])
    rep.line()
    rep.line("5 mL vial, liquid from z_b: mean gas path and response")
    rows = []
    top = {n: lc.k_column(n, Z_BOTTOM, 5.0, rv) for n in ("Lu-177", "F-18")}
    for z in HEIGHTS:
        g = m.column_path(lc.column_rays(z, 5.0, rv))
        kl, kf = lc.k_column("Lu-177", z, 5.0, rv), lc.k_column("F-18", z, 5.0, rv)
        rows.append([z, g, kl, kf, kl / top["Lu-177"], kf / top["F-18"]])
    rep.table(["z_b/cm", "Gbar/cm", "K Lu", "K F", "Lu/Lu(8)", "F/F(8)"], rows,
              [".1f", ".4f", ".4f", ".3f", ".4f", ".4f"])
    k1, k2 = lc.k_column("Lu-177", 4.7, 5.0, rv), lc.k_column("Lu-177", 3.7, 5.0, rv)
    k0 = lc.k_column("Lu-177", 4.2, 5.0, rv)
    rep.kv("slope of K at z_b = 4.2 cm, Lu-177", (k1 - k2) / k0 * 10.0, ".2f", "% per mm")
    rep.line()
    rep.line(f"Loss in liquid and wall, 2 mL column from z = {Z_BOTTOM:.0f} cm (3-D paths)")
    rows = []
    for r in (0.45, 0.8, 1.1, 1.5):
        rays = lc.column_rays(Z_BOTTOM, 2.0, r)
        rows.append([r] + [m.container_transmission(e, rays) for e in (30.0, 140.511, 208.3662, 511.0)])
    rep.table(["radius/cm", "T(30)", "T(140.5)", "T(208)", "T(511)"], rows,
              [".2f", ".4f", ".4f", ".4f", ".4f"])
    rep.line()
    for name, v, r in (("vial 5 mL", 5.0, rv), ("syringe 2 mL", 2.0, rs)):
        rays = lc.column_rays(Z_BOTTOM, v, r)
        g = m.column_path(rays) / g0
        kk = lc.k_column("Lu-177", Z_BOTTOM, v, r)
        rep.kv(f"{name}, Lu-177: Gbar/G(centre)", g, ".4f")
        rep.kv(f"{name}, Lu-177: loss factor", kk / lc.k_column("Lu-177", Z_BOTTOM, v, r, False), ".4f")
        rep.kv(f"{name}, Lu-177: K/K(point)", kk / lc.k_resp("Lu-177"), ".4f")
    rep.line()
    k_ref = {n: lc.k_resp(n) for n in NUCS}
    rep.line(f"Column from z = {Z_BOTTOM:.0f} cm; K/K(point, centre, no container)")
    for name, rad, vols in (("vial r=1.1", rv, cc["volumes_mL"]),
                            ("syringe r=0.45", rs, [0.5, 1.0, 2.0, 5.0])):
        rows = [[v, lc.column_height(v, rad)]
                + [lc.k_column(n, Z_BOTTOM, v, rad) / k_ref[n] for n in NUCS] for v in vols]
        rep.line(name)
        rep.table(["V/mL", "h/cm"] + NUCS, rows, [".1f", ".2f", ".4f", ".4f", ".4f", ".4f"])
    rep.line()
    for n in NUCS:
        rep.kv(f"5 mL: syringe/vial, {n}",
               lc.k_column(n, Z_BOTTOM, 5.0, rs) / lc.k_column(n, Z_BOTTOM, 5.0, rv), ".4f")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
