"""WE 2-8 (A): partial-volume recovery of small lesions and the choice of
nuclide -- RC at the centre of a sphere for the Vision-sized scanner
(eq-ch02-rc). Gaussian blur (a teaching model). The example: a lesion shrinks
from 14 to 7 mm and its true SUV stays 5 in a background of 1.

sharp_cloud() repeats the recovery with a positron cloud that has a sharp
centre and long tails, to see in which direction the Gaussian is wrong.
"""
from __future__ import annotations

import numpy as np

import model
import we1_resolution
from inputs import data
from homayoun.report import Report, write_csv

DIAMS = [5, 10, 13, 17, 22, 28, 37]                    # mm


def d_half(fwhm: float) -> float:
    """Sphere diameter with RC = 0.5 (bisection)."""
    lo, hi = 0.1, 100.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if model.rc_sphere_centre(mid, fwhm) < 0.5:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# [start: solve]
def solve():
    _, _, _, out, _ = we1_resolution.solve()
    fw = {n: v[0]["total"] for n, v in out.items()}         # mm FWHM
    rc = {n: [model.rc_sphere_centre(d, f) for d in DIAMS]
          for n, f in fw.items()}
    half = {n: d_half(f) for n, f in fw.items()}
    return fw, rc, half
# [end: solve]


def shrinking():
    """(nuclide, RC at 14 and 7 mm, SUV read at 14 and 7 mm, change)."""
    fw, _, _ = solve()
    rows = []
    for n, g in fw.items():
        a, b = (model.rc_sphere_centre(d, g) for d in (14.0, 7.0))
        s1, s2 = 1 + 4 * a, 1 + 4 * b
        rows.append([n, a, b, s1, s2, 100 * (s2 / s1 - 1)])
    return rows


def sharp_cloud(nuc, share, n=1_000_000, d=10.0):
    """Recovery (centre, mean) of a d-mm sphere when the distance from birth to
    annihilation follows r e^{-r/a} (sharp centre, long tail) with a mean of
    `share` times the published path length; crystal and acollinearity stay a
    Gaussian with the 1.25 of eq-ch02-moses."""
    _, _, _, out, _ = we1_resolution.solve()
    b = out[nuc][0]
    sig = 1.25 * np.hypot(b["detector"], b["acollinearity"]) / model.FWHM_PER_SIGMA
    mean = share * data.nuc(nuc)["range_water_mm"]["mean"]
    rng = np.random.default_rng(12)

    def direction():
        u = rng.normal(size=(n, 3))
        return u / np.linalg.norm(u, axis=1)[:, None]
    move = (direction() * rng.gamma(2.0, mean / 2.0, n)[:, None]
            + rng.normal(scale=sig, size=(n, 3)))
    birth = direction() * (d / 2 * rng.random(n) ** (1 / 3))[:, None]
    inside = lambda p: float(np.mean(np.sum(p * p, axis=1) <= d * d / 4))  # noqa: E731
    return inside(move), inside(birth + move)


def main():
    fw, rc, half = solve()
    r = Report()
    r.table(["nuclide", "Gamma mm", "d(RC=0.5) mm", "d / Gamma"],
            [[n, fw[n], half[n], half[n] / fw[n]] for n in fw],
            ["s", ".2f", ".1f", ".2f"])
    r.line()
    r.table(["d mm"] + list(fw), [[d] + [rc[n][i] for n in fw]
                                  for i, d in enumerate(DIAMS)],
            ["d"] + [".3f"] * len(fw))
    r.line()
    i10 = DIAMS.index(10)
    r.kv("RC(10 mm): Ga-68 / F-18", rc["Ga-68"][i10] / rc["F-18"][i10], ".2f")
    r.kv("RC(10 mm): Rb-82 / F-18", rc["Rb-82"][i10] / rc["F-18"][i10], ".2f")
    r.kv("measured SUV of a 10-mm SUV-5 sphere, F-18", 5 * rc["F-18"][i10], ".2f")
    r.kv("same with Ga-68", 5 * rc["Ga-68"][i10], ".2f")
    r.line()
    r.line("Mean over the sphere (spill-out, Monte Carlo, 200 000 points):")
    r.table(["d mm"] + list(fw),
            [[d] + [model.rc_sphere_mean(d, fw[n]) for n in fw]
             for d in (10, 17, 28)], ["d"] + [".3f"] * len(fw))
    r.line()
    r.line("A lesion shrinks from 14 to 7 mm; true SUV 5, background 1:")
    r.table(["nuclide", "RC 14", "RC 7", "SUV 14", "SUV 7", "change %"],
            shrinking(), ["s", ".3f", ".3f", ".2f", ".2f", ".0f"])
    r.line()
    r.line("10-mm sphere, cloud with a sharp centre and long tails, whose mean")
    r.line("distance is 0.7 or 1.0 of the path length (10^6 points):")
    rows = []
    for n in fw:
        (c1, m1), (c2, m2) = (sharp_cloud(n, q) for q in (0.7, 1.0))
        rows.append([n, rc[n][i10], c1, c2, model.rc_sphere_mean(10, fw[n]), m1, m2])
    r.table(["nuclide", "centre G", "0.7", "1.0", "mean G", "0.7", "1.0"], rows,
            ["s"] + [".2f"] * 6)
    r.save("companion/ch02/expected/we8_rc.txt")

    d = np.linspace(1.0, 45.0, 89)
    write_csv("diagrams/data/ch02-rc.csv", ["d"] + ["f18", "ga68", "rb82"],
              [[x] + [model.rc_sphere_centre(x, fw[n]) for n in fw] for x in d])


if __name__ == "__main__":
    main()
