"""How the patient's kerma rate falls close to the body. Chapter 32's own
Monte Carlo (l_patient_mc.run, uniform water cylinder) is called for rings at
several distances from the body axis; f(r) is the air kerma relative to the
same activity as a bare point at the same distance. At 1 m the chapter keeps
the published Chapter 32 value. Results are cached in expected/near_body.json;
run with --refresh to repeat (about a minute).
Output: expected/near_body.txt, diagrams/data/ch35-near.csv"""
import json
import math
import os
import sys

import common as c
from common import Report, m, ROOT, load
from homayoun.report import write_csv

OUT = os.path.join(ROOT, "companion", "ch35", "expected", "near_body.json")
RINGS_CM = (30.0, 40.0, 50.0, 70.0, 100.0, 150.0, 200.0)
HIST, SEED, RADIUS_CM = 1000000, 3500, 12.0
HIST_USED = 4000000          # at 0.5 m, the distance the working day uses


# [start: solve]
def simulate(ring_cm, n=HIST, seed=SEED):
    """f at one distance from the axis: all photons, uncollided, standard error."""
    v = load(32, "l_patient_mc").run(RADIUS_CM, n, seed, ring=ring_cm)
    return {"ring_cm": ring_cm, "all": float(v["near_all"]), "unc": float(v["near_unc"]),
            "se": float(v["se_near"]), "n": n, "seed": seed}


def table():
    with open(OUT, encoding="utf-8") as fh:
        return json.load(fh)


def factor(r_m):
    """f(r): Chapter 32's published value at 1 m, the cached run elsewhere
    (log-log between the computed distances, no value outside them)."""
    if abs(r_m - 1.0) < 1e-9:
        return c.patient_factor()
    t = [(v["ring_cm"] / 100.0, v["all"]) for v in table()]
    for (a, fa), (b, fb) in zip(t[:-1], t[1:]):
        if a - 1e-9 <= r_m <= b + 1e-9:
            return m.loglog(r_m, a, b, fa, fb)
    raise ValueError(f"no patient factor at {r_m} m")
# [end: solve]


def uncollided_by_integral(ring_cm, half_cm, length_cm, mu):
    """Second route for the uncollided part: a point-by-point sum over the
    cylinder (midpoint rule) with attenuation along each straight path."""
    R, tot, nr, na, nz = RADIUS_CM, 0.0, 16, 32, 120
    zs = [half_cm * (-1 + (2 * j + 1) / 3.0) for j in range(3)]
    for i in range(nr):
        rho = R * math.sqrt((i + 0.5) / nr)
        for k in range(na):
            a = 2 * math.pi * (k + 0.5) / na
            dx, dy = ring_cm - rho * math.cos(a), -rho * math.sin(a)
            h = math.hypot(dx, dy)
            # chord from the source point to the surface, in the plane
            b = (rho * math.cos(a) * dx + rho * math.sin(a) * dy) / h
            chord = -b + math.sqrt(b * b + R * R - rho * rho)
            for q in range(nz):
                z = length_cm * ((q + 0.5) / nz - 0.5)
                for zd in zs:
                    d2 = h * h + (zd - z) ** 2
                    slant = math.sqrt(d2) / h
                    tot += math.exp(-mu * chord * slant) / d2
    return tot / (nr * na * nz * len(zs)) * ring_cm ** 2


def main():
    if "--refresh" in sys.argv or not os.path.exists(OUT):
        with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
            json.dump([simulate(d, HIST_USED if d == 50.0 else HIST, SEED + i) for i, d in enumerate(RINGS_CM)], fh, indent=1)
    t = table()
    r = Report()
    r.line("patient over bare point at the same distance from the body axis")
    r.table(["r (cm)", "all", "se", "uncollided"], [[v["ring_cm"], v["all"], v["se"], v["unc"]] for v in t],
            [".0f", ".4f", ".4f", ".4f"])
    r.kv("Chapter 32 published value at 1 m", c.patient_factor(), ".4f")
    f05 = factor(0.5)
    r.kv("used at 0.5 m", f05, ".4f")
    r.kv("rate at 0.5 m over rate at 1 m", 4 * f05 / c.patient_factor(), ".3f")
    r.kv("the inverse-square law would give", 4.0, ".1f")
    r.kv("0.621 used at 0.5 m: too high by", c.patient_factor() / f05, ".3f")
    r.line()
    q = load(32, "common").reg("patient_mc")
    mu = float(load(33, "model").make_medium("water").mu(0.51099895))
    un = uncollided_by_integral(50.0, q["ring_half_height_cm"], q["length_cm"], mu)
    v = [x for x in t if x["ring_cm"] == 50.0][0]
    r.kv("uncollided at 0.5 m, direct sum over the cylinder", un, ".4f")
    r.kv("uncollided at 0.5 m, Monte Carlo", v["unc"], ".4f")
    write_csv("diagrams/data/ch35-near.csv", ["r_m", "body", "point"],
              [[x["ring_cm"] / 100.0, x["all"] * (100.0 / x["ring_cm"]) ** 2 * c.gamma_f18() * 250.0,
                c.patient_factor() * (100.0 / x["ring_cm"]) ** 2 * c.gamma_f18() * 250.0] for x in t])
    r.save("companion/ch35/expected/near_body.txt")


if __name__ == "__main__":
    main()
