"""Chapter 2: what happens to a million photon pairs (sec-ch02-d-sensitivity),
and simulated lines of response (sec-ch02-c-coincidence, sec-ch02-c-scatter).

The patient is a uniform 75-L cylinder, 170 cm long, centred in the teaching
scanner (ring 88.6 cm, axial field 26.1 cm). A pair is followed on a straight
line. Scattered photons are dropped here: a pair counts as a true coincidence
only if neither photon interacts in the body (A-036, tag c).
"""
from __future__ import annotations

import math

import numpy as np

import model
import photons
from inputs import data, beta_plus, scanner_hs1, T_HALF_F18 as TH
from homayoun.report import Report, write_csv

RING = data.reg("pet_scanners.vision_ring_cm")
AFOV = data.reg("hs1.afov_cm")


def exits(p, u, rb, half_len):
    """Distance from p along u to the surface of the body cylinder."""
    a = u[0] ** 2 + u[1] ** 2
    b = p[0] * u[0] + p[1] * u[1]
    c = p[0] ** 2 + p[1] ** 2 - rb * rb
    t = (-b + np.sqrt(b * b - a * c)) / a
    with np.errstate(divide="ignore"):
        tz = (np.sign(u[2]) * half_len - p[2]) / u[2]
    return np.minimum(t, tz)


# [start: solve]
def solve():
    j = data.reg("teach02.journey")
    vol = 1000 * data.reg("pet_protocol.body_volume_L")
    ln, n = j["length_cm"], int(j["events"])
    rb = math.sqrt(vol / (math.pi * ln))
    mu = photons.mu_rho_511("water") * data.reg("materials06.water_density_20C")
    rng = np.random.default_rng(int(j["seed"]))
    r, ph = rb * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
    p = np.array([r * np.cos(ph), r * np.sin(ph), ln * (rng.random(n) - 0.5)])
    cz, az = 2 * rng.random(n) - 1, 2 * np.pi * rng.random(n)
    sz = np.sqrt(1 - cz * cz)
    u = np.array([sz * np.cos(az), sz * np.sin(az), cz])
    hits, path = [], []
    for sign in (1, -1):
        v = sign * u
        t = exits(p, v, RING / 2, 1e9)
        hits.append(np.abs(p[2] + t * v[2]) <= AFOV / 2)
        path.append(exits(p, v, rb, ln / 2))
    both = hits[0] & hits[1]
    live = [rng.random(n) < np.exp(-mu * q) for q in path]
    eps = model.detection_efficiency(16.4, beta_plus("F-18"),
                                     model.line_source_acceptance(70, AFOV, RING))
    seen = [rng.random(n) < eps for _ in (0, 1)]
    out = both & live[0] & live[1]
    rec = out & seen[0] & seen[1]
    one = sum((h & lv & s).astype(int) for h, lv, s in zip(hits, live, seen)) == 1
    chord = path[0] + path[1]
    return dict(rb=rb, n=n, f_ring=both.mean(), f_out=out.mean(), f_rec=rec.mean(),
                f_one=one.mean(), eps=eps, chord=chord[both].mean(),
                surv=out.sum() / both.sum())
# [end: solve]


def lines():
    """Lines of response of two hot points: true, scattered, random."""
    rng = np.random.default_rng(3)
    ring = 10.0
    pts = [(-2.4, 1.0), (2.8, -1.6)]
    rows = {"true": [], "scat": [], "rand": []}

    def hit(x, y, a):
        c, s = math.cos(a), math.sin(a)
        b = x * c + y * s
        t = -b + math.sqrt(b * b - (x * x + y * y - ring * ring))
        return x + t * c, y + t * s
    for k in range(200):
        x, y = pts[k % 2]
        a = math.pi * rng.random()
        rows["true"].append([*hit(x, y, a), *hit(x, y, a + math.pi)])
    for k in range(60):
        x, y = pts[k % 2]
        a = 2 * math.pi * rng.random()
        d = 2.5 * rng.random()
        bend = math.radians(12 + 33 * rng.random()) * rng.choice([-1, 1])
        x2, y2 = x + d * math.cos(a), y + d * math.sin(a)
        rows["scat"].append([*hit(x2, y2, a + bend), *hit(x, y, a + math.pi)])
        a1, a2 = 2 * math.pi * rng.random(2)
        rows["rand"].append([ring * math.cos(a1), ring * math.sin(a1),
                             ring * math.cos(a2), ring * math.sin(a2)])
    for k, v in rows.items():
        write_csv(f"diagrams/data/ch02-lor-{k}.csv", ["x1", "y1", "x2", "y2"],
                  [[round(q, 3) for q in w] for w in v])


def main():
    s = solve()
    sc = scanner_hs1()
    r = Report()
    r.line("The fate of photon pairs born in the patient (simulation, tag c)")
    r.kv("body cylinder: radius", s["rb"], ".1f", "cm")
    r.kv("pairs followed", f"{s['n']:,}")
    r.line()
    r.table(["of every million pairs", "pairs"],
            [["born in the body", 1e6],
             ["line meets the ring at both ends", 1e6 * s["f_ring"]],
             ["... and neither photon interacts", 1e6 * s["f_out"]],
             ["... and both are recorded", 1e6 * s["f_rec"]],
             ["exactly one direct photon recorded", 1e6 * s["f_one"]]], ["s", ",.0f"])
    r.line()
    r.kv("mean chord of the lines that meet the ring", s["chord"], ".1f", "cm", 48)
    r.kv("share of them that leave the body intact", s["surv"], ".3f", "", 48)
    r.kv("efficiency of one crystal", s["eps"], ".3f", "", 48)
    a0 = data.reg("pet_protocol.fdg_activity_MBq") if "fdg_activity_MBq" in \
        data.register()["pet_protocol"] else 250.0
    a1 = a0 * math.exp(-math.log(2) * 60 / TH)
    pairs = a1 * 1e6 * beta_plus("F-18")
    conc = model.operating_concentration(a0, 60, TH, 75)
    t = float(model.count_rates(conc, sc)[0])
    r.line()
    r.kv("pairs born per second at the scan start", pairs, ".3e", "1/s", 48)
    r.kv("recorded per second, this simulation", pairs * s["f_rec"] / 1e3, ".0f",
         "kcps", 48)
    r.kv("true rate of the HS-1 phantom model", t / 1e3, ".1f", "kcps", 48)
    r.kv("HS-1: one pair in", pairs / t, ".0f", "pairs", 48)
    r.kv("HS-1: singles per true coincidence", sc.singles / sc.trues, ".0f", "", 48)
    r.save("companion/ch02/expected/journey.txt")
    lines()


if __name__ == "__main__":
    main()
