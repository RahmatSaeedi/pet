"""Plot data of the Chapter 2 figures that no lesson program writes.

Every input comes from the model, the lesson programs or the register, so a
figure cannot disagree with the text. Outputs: diagrams/data/ch02-*.csv and
expected/figures.txt (the few numbers the text quotes from here).
"""
from __future__ import annotations

import math

import numpy as np

import model
import photons
from inputs import data, scanner_hs1, range_fwhm, T_HALF_F18 as TH
from homayoun.report import Report, write_csv

LAM = math.log(2) / TH
MEC2 = 1000 * data.constant("me_c2_MeV")


def decay_curve():
    """Activity of the 8:00 patient, minutes after the injection."""
    write_csv("diagrams/data/ch02-day.csv", ["t", "a"],
              [[t, 250 * math.exp(-LAM * t)] for t in range(0, 121, 2)])


def wander():
    """End points of positrons (projected, mm) with the published mean range.
    The shape of the spread is a simplification: r follows a Gamma law with
    shape 2 and the right mean; directions are isotropic. One crooked track."""
    rng = np.random.default_rng(8)
    for n in ("F-18", "Ga-68", "Rb-82"):
        mean = data.nuc(n)["range_water_mm"]["mean"]
        r = rng.gamma(2.0, mean / 2.0, 150)
        c = 2 * rng.random(150) - 1
        a = 2 * np.pi * rng.random(150)
        s = np.sqrt(1 - c * c)
        write_csv(f"diagrams/data/ch02-ends-{n.split('-')[0]}.csv", ["x", "y"],
                  [[round(u, 3), round(v, 3)] for u, v in zip(r * s * np.cos(a),
                                                              r * s * np.sin(a))])
    pos, d, pts = np.zeros(2), 0.35, [(0.0, 0.0)]
    for k in range(26):                      # steps shrink, kinks grow
        d += rng.normal(scale=0.25 + 0.05 * k)
        pos = pos + (1.0 - 0.033 * k) * np.array([math.cos(d), math.sin(d)])
        pts.append(tuple(pos))
    write_csv("diagrams/data/ch02-track.csv", ["x", "y"],
              [[round(x, 3), round(y, 3)] for x, y in pts])
    write_csv("diagrams/data/ch02-track-ends.csv", ["x", "y"],
              [[round(x, 3), round(y, 3)] for x, y in (pts[0], pts[-1])])


def attenuation():
    s = photons.solve()
    write_csv("diagrams/data/ch02-atten.csv", ["x", "w", "lso", "bgo"],
              [[x / 10, math.exp(-s["mu_w"] * x / 10), math.exp(-s["mu_lso"] * x / 10),
                math.exp(-s["mu_bgo"] * x / 10)] for x in range(0, 401, 2)])


def spectrum(r):
    """Recorded energy of direct photons and of photons that scattered once in
    the body (Klein-Nishina angles), blurred by the crystal's resolution."""
    e1 = np.linspace(MEC2 / 3 + 0.05, MEC2 - 0.05, 1400)
    cos = 1 - MEC2 * (1 / e1 - 1 / MEC2)
    kn = (e1 / MEC2) ** 2 * (e1 / MEC2 + MEC2 / e1 - 1 + cos ** 2)
    pdf = kn / e1 ** 2                       # d(cos)/dE' = m c^2 / E'^2
    pdf /= pdf.sum()
    res = data.reg("pet_scanners.dmi_energy_resolution")
    sig = lambda e: res * np.sqrt(e * MEC2) / model.FWHM_PER_SIGMA   # noqa: E731
    e = np.arange(100, 651, 2.0)
    g = lambda m: np.exp(-0.5 * ((e - m) / sig(m)) ** 2) / (sig(m) * 2.50663)   # noqa: E731
    scat = sum(p * g(m) for p, m in zip(pdf, e1))
    write_csv("diagrams/data/ch02-spectrum.csv", ["e", "dir", "sc"],
              [[a, round(1000 * b, 5), round(1000 * c, 5)] for a, b, c in zip(e, g(MEC2), scat)])
    r.line("Photons scattered once in the body, share inside an energy window")
    rows = []
    for lo, hi in ((435, 585), (425, 650), (470, 570)):
        s1 = sum(p * model.gauss_fraction(lo, hi, m, sig(m) * model.FWHM_PER_SIGMA)
                 for p, m in zip(pdf, e1))
        s0 = model.gauss_fraction(lo, hi, MEC2, sig(MEC2) * model.FWHM_PER_SIGMA)
        rows.append([f"{lo}-{hi} keV", s0, s1])
    r.table(["window", "direct", "scattered"], rows, ["s", ".3f", ".3f"])
    # a pair needs both photons: T goes as (direct share)^2; in a scattered pair
    # one photon is direct and one has turned. NEC without randoms.
    sc = scanner_hs1()
    q0 = sc.sf / (1 - sc.sf)
    rows = []
    for lo in (435, 450, 460, 470, 475, 480, 490, 500):
        d = model.gauss_fraction(lo, 585, MEC2, sig(MEC2) * model.FWHM_PER_SIGMA)
        s1 = sum(p * model.gauss_fraction(lo, 585, m, sig(m) * model.FWHM_PER_SIGMA)
                 for p, m in zip(pdf, e1))
        rows.append([lo, d, s1])
    d0, s0 = rows[0][1:]
    out = []
    for lo, d, s1 in rows:
        t, x = (d / d0) ** 2, q0 * d * s1 / (d0 * s0)
        out.append([lo, t, x / q0, t * t / (t + x) * (1 + q0)])
    r.line()
    r.line("Lower edge of the window moved up (upper edge 585 keV), relative to 435")
    r.table(["edge keV", "true pairs", "scattered pairs", "NEC"], out,
            ["d", ".2f", ".2f", ".2f"])


def pulses():
    """Random arrival times of two crystals (schematic, rates exaggerated)."""
    for seed in range(5000):         # a legible draw: spaced pulses, two accidents
        rng = np.random.default_rng(seed)
        a = 5 + 13 * np.arange(7) + rng.uniform(0, 8, 7)
        b = 5 + 13 * np.arange(7) + rng.uniform(0, 8, 7)
        d = np.abs(a[:, None] - b[None, :])
        if (d <= 2).sum() == 2 and not ((d > 2) & (d < 3)).any():
            break
    rows = [[0, t, int(np.any(np.abs(b - t) <= 2.0))] for t in a]
    rows += [[1, t, int(np.any(np.abs(a - t) <= 2.0))] for t in b]
    write_csv("diagrams/data/ch02-pulses.csv", ["d", "t", "hit"], rows)


def dead():
    tau = scanner_hs1().dead_s
    write_csv("diagrams/data/ch02-dead.csv", ["n", "par", "non"],
              [[n, model.paralyzable(n * 1e6, tau) / 1e6,
                model.nonparalyzable(n * 1e6, tau) / 1e6] for n in range(0, 161, 2)])


def pairs_by_size():
    mu = photons.solve()["mu_w"]
    write_csv("diagrams/data/ch02-size.csv", ["d", "p"],
              [[d, 100 * math.exp(-mu * d)] for d in range(10, 46)])


def shares(r):
    """What one second of prompts is made of, and what it is worth."""
    sc = scanner_hs1()
    rows = []
    for k, a in enumerate((model.operating_concentration(250, 60, TH, 75), 10.0, 33.92,
                           60.0)):
        t, s, q = (float(v) / 1e3 for v in model.count_rates(a, sc)[:3])
        rows.append([k, a, t, s, q, float(model.necr(t, s, q, 1))])
    write_csv("diagrams/data/ch02-shares.csv", ["k", "a", "T", "S", "R", "N"], rows)
    r.line()
    r.table(["a kBq/mL", "T", "S", "R", "NECR", "NECR/P %"],
            [[a, t, s, q, n, 100 * n / (t + s + q)] for _, a, t, s, q, n in rows],
            [".2f", ".0f", ".0f", ".0f", ".0f", ".0f"])


def slabs():
    """Profile of a 10-mm wide hot slab seen with three resolutions."""
    from inputs import data as d
    blur = [model.resolution_budget(d.reg("hs1.crystal_mm")[0], range_fwhm(n),
                                    886.0)["total"] for n in ("F-18", "Ga-68", "Rb-82")]
    rows = []
    for i in range(-100, 101):
        x = i / 5
        row = [x, 1.0 if abs(x) <= 5 else 0.0]
        for g in blur:
            s = math.sqrt(2) * g / model.FWHM_PER_SIGMA
            row.append(0.5 * (math.erf((5 - x) / s) + math.erf((5 + x) / s)))
        rows.append(row)
    write_csv("diagrams/data/ch02-slab.csv", ["x", "true", "f", "ga", "rb"], rows)


def bent_line(r, turn=30.0, after=8.0, radius=44.3):
    """How far the recorded line misses an annihilation at the centre when one
    photon turns by `turn` degrees `after` cm from it."""
    c, s = math.cos(math.radians(turn)), math.sin(math.radians(turn))
    t = -after * c + math.sqrt((after * c) ** 2 + radius ** 2 - after ** 2)
    x, y = after + t * c, t * s
    miss = radius * y / math.hypot(x + radius, y)
    r.kv(f"turn {turn:.0f} deg, {after:.0f} cm after birth: line misses by",
         f"{miss:.1f}", "cm")
    r.line()


def puzzle(r):
    """The 2 x 2 puzzle of the reconstruction lesson (one round of multiplicative
    corrections), and the weights of the ramp filter."""
    m = np.full((2, 2), 2.5)
    m = m * (np.array([3, 7]) / m.sum(1))[:, None]
    m = m * (np.array([4, 6]) / m.sum(0))[None, :]
    r.line("2 x 2 puzzle, after rows and columns: "
           + " ".join(f"{v:.2f}" for v in m.ravel()))
    d1, d2 = m[0, 0] + m[1, 1], m[0, 1] + m[1, 0]
    m = m * np.array([[5 / d1, 5 / d2], [5 / d2, 5 / d1]])
    r.line("after the two diagonals:              "
           + " ".join(f"{v:.2f}" for v in m.ravel()))
    w = [-4 / (math.pi * n) ** 2 for n in range(1, 20001, 2)]
    r.line("ramp filter, weights at 1, 3, 5:      "
           + " ".join(f"{v:.4f}" for v in w[:3]))
    r.kv("sum of all weights", 1 + 2 * sum(w), ".5f")
    r.line()


def main():
    r = Report()
    puzzle(r)
    bent_line(r)
    decay_curve()
    wander()
    attenuation()
    spectrum(r)
    pulses()
    dead()
    pairs_by_size()
    shares(r)
    slabs()
    r.save("companion/ch02/expected/figures.txt")


if __name__ == "__main__":
    main()
