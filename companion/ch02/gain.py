"""Chapter 2 lesson (sec-ch02-h-supply): how many times more true lines does a
106-cm ring collect than a 26-cm ring, for a whole body and for one organ?

Simple model (the body cylinder of journey.py, A-022 and A-036): a pair counts
if both photons leave the body without an interaction and both meet the ring.
No scatter, no randoms, no time of flight, the same crystals. The short scanner
moves along 106 cm of body, so every slice spends only 26.1/106 of the time in
it. The long scanner stands still. "narrow" keeps only lines whose two ends are
less than 28 cm apart along the ring (85 crystal rows of 3.3 mm), the mode used
in the patient study of Alberts et al. 2021.
"""
from __future__ import annotations

import math

import numpy as np

import photons
from inputs import data, published
from homayoun.report import Report

RING = data.reg("pet_scanners.vision_ring_cm")
SHORT = published("vision")["afov_cm"]
LONG = published("quadra_mrd85")["afov_cm"]
ROW_CM = LONG / 322                      # a ring difference of 322 spans the ring


# [start: solve]
def pairs_seen(ring_cm, part_cm, widest_cm, rng, n=4_000_000):
    """Share of the pairs born in the middle `part_cm` of the body that leave it
    and meet a ring of length ring_cm at both ends."""
    rb = math.sqrt(1000 * data.reg("pet_protocol.body_volume_L")
                   / (math.pi * data.reg("teach02.journey")["length_cm"]))
    mu = photons.mu_rho_511("water") * data.reg("materials06.water_density_20C")
    r, ph = rb * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
    z, cz = part_cm * (rng.random(n) - 0.5), 2 * rng.random(n) - 1
    s2 = 1 - cz * cz
    b = r * np.cos(ph) * np.sqrt(s2)     # the line lies along x, seen from above

    def ends(radius):
        root = np.sqrt(b * b + s2 * (radius ** 2 - r * r))
        return (-b + root) / s2, (b + root) / s2
    t1, t2 = ends(RING / 2)
    q1, q2 = ends(rb)
    z1, z2 = z + t1 * cz, z - t2 * cz
    hit = ((np.abs(z1) < ring_cm / 2) & (np.abs(z2) < ring_cm / 2)
           & (np.abs(z1 - z2) < widest_cm))
    return float(np.mean(hit * np.exp(-mu * (q1 + q2))))


def solve():
    rng = np.random.default_rng(4)
    out = []
    short = {p: pairs_seen(SHORT, p, 1e9, rng) for p in (SHORT, 2.0)}
    for name, wide in (("all lines", 1e9), ("narrow", 85 * ROW_CM)):
        whole = pairs_seen(LONG, LONG, wide, rng) / (short[SHORT] * SHORT / LONG)
        region = pairs_seen(LONG, SHORT, wide, rng) / short[SHORT]
        middle = pairs_seen(LONG, 2.0, wide, rng) / short[2.0]
        out.append([name, whole, region, middle])
    return out
# [end: solve]


def main():
    rows = solve()
    g = data.reg("pet_scanners.lafov_patient_gain")
    r = Report()
    r.line("True lines per minute, 106-cm ring over 26.1-cm ring (simple model)")
    r.table(["lines kept", "106 cm body", "26 cm region", "middle 2 cm"], rows,
            ["s", ".1f", ".1f", ".1f"])
    r.line()
    r.line("Patients, 106 cm of body (Alberts et al. 2021, narrow mode):")
    r.kv("equal lesion counts", g["vision_min"] / g["lesion_min"], ".1f")
    r.kv("equal signal to noise", g["vision_min"] / g["snr_min"], ".1f")
    r.save("companion/ch02/expected/gain.txt")


if __name__ == "__main__":
    main()
