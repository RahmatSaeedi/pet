"""Lesson sec-ch43-c-boundary: where an area boundary falls (one uptake room).
Annual dose D(r,t) = D1 tau(t) T / r^2 with D1 and mu read from Chapters 34/33.
Output: expected/l_c3_boundary.txt"""
import common as c
from common import Report, m


def main():
    d = c.m.reg("rad_designation")
    w = c.m.reg("wall_options")
    d1 = c.m.published(34, "uptake_room.D1_annual_at_1m")
    mu = c.m.published(34, "atten.mu_concrete_511keV_total")
    r = Report()
    r.kv("D1 uptake room, 1 m, unshielded", d1, ".3f", "mSv/a")
    mu33 = c.m.published(33, "attenuation.concrete.0p511MeV.mu_per_cm_no_coherent")
    r.kv("mu concrete 511 keV, no coherent (Ch 33, pairs with B)", mu33, ".4f", "1/cm")
    r.kv("mu concrete 511 keV, total (Ch 34, narrow beam only)", mu, ".4f", "1/cm")
    r.line()
    # [start: solve]
    rows = []
    for t in w["thickness_cm"]:
        b, mfp = c.m.transmission(t)
        rc, rs, rp = [c.m.boundary_radius(lim, t) for lim in (
            d["controlled_mSv_per_a"], d["supervised_mSv_per_a"],
            d["public_constraint_mSv_per_a"])]
        # with a wall the relation holds only beyond the outer face
        face = w["source_to_wall_face_m"] if t else 0.0
        rows.append([t, mfp, b] + [f"{x:.2f}" if x >= face else "-" for x in (rc, rs, rp)])
    # [end: solve]
    r.table(["t cm", "mu t", "tau", "r_ctrl m", "r_sup m", "r_pub m"], rows,
            [".0f", ".3f", ".4f", "", "", ""])
    r.line("(-: the dose is below the threshold everywhere beyond the outer face at 1.5 m)")
    r.line()
    b, _ = c.m.transmission(20)
    r.kv("tau(20 cm) / tau(0)", b, ".4f")
    r.kv("r(20 cm)/r(0) controlled", c.m.boundary_radius(6, 20) / c.m.boundary_radius(6, 0), ".4f")
    r.kv("sqrt(tau(20 cm))", b ** 0.5, ".4f")
    r.line()
    r.line("looseness: point buildup (here) against the slab Monte Carlo of Chapter 34")
    import csv, os
    mc = {}
    with open(os.path.join(c.ROOT, "diagrams", "data", "ch34-transmission.csv"), encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["mat"] == "2":
                mc[float(row["x_cm"])] = float(row["B"])
    rows2 = []
    for t in (10, 20, 30):
        b, _ = c.m.transmission(t)
        rows2.append([t, b, mc[float(t)], b / mc[float(t)], (b / mc[float(t)]) ** 0.5])
    r.kv("supervised radius behind 20 cm with the slab value", (d1 * mc[20.0] / d["supervised_mSv_per_a"]) ** 0.5, ".2f", "m")
    b, x = c.m.transmission(20)
    r.kv("20 cm: uncollided part / buildup", f"{2.718281828459045 ** -x:.4f} / {b * 2.718281828459045 ** x:.2f}")
    r.kv("ln 2 / mu, narrow beam", 0.6931 / mu33, ".2f", "cm")
    r.table(["t cm", "tau point", "tau slab MC", "ratio", "sqrt ratio"], rows2,
            [".0f", ".4f", ".4f", ".2f", ".2f"])
    r.save(c.OUT + "l_c3_boundary.txt")
    from homayoun.report import write_csv
    face = w["source_to_wall_face_m"]
    rr = [1.0 + 0.1 * k for k in range(0, 71)]
    write_csv("diagrams/data/ch43-boundary.csv", ["r", "t0", "t10", "t20", "t30"],
              [[x] + [c.m.dose_at(x, t) if t == 0 or x >= face - 1e-9 else float("nan") for t in w["thickness_cm"]] for x in rr], ".6g")


if __name__ == "__main__":
    main()
