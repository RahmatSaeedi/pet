"""Plot data and numbers of the lesson on a hole in the wall (sec-ch57-d-pen).

theta is the angle between a straight RAY and the axis of a bore that is
perpendicular to the wall. It is not the tilt of a drilled bore: a straight
bore stays open along its own axis at any tilt (see `tilted_bore_closes_deg`).
Every kept I-131 gamma line is summed with its air-kerma weight; the weights
and the lead coefficients are those of the wall lesson (l_d.py).
Output: diagrams/data/ch57-pen.csv, companion/ch57/expected/fig_pen.txt
"""
import math
import common as c
import model as m
from homayoun.report import Report, write_csv

A, W, E = c.PEN["bore_radius_mm"], c.PEN["wall_mm"], 0.364489
mu = c.mu_total("lead")
kept, _ = c.weights("I-131")


def through_hole(theta_deg: float) -> float:
    """All lines, along the ray with the least lead at this angle."""
    L = m.min_wall_path_cm(A, W, theta_deg)
    return m.transmission(kept, mu, L) if L > 0 else 1.0     # no lead: every line passes


def no_hole(theta_deg: float) -> float:
    """All lines, same direction, wall without the bore."""
    return m.transmission(kept, mu, W / 10 / math.cos(math.radians(theta_deg)))


def open_fraction(theta_deg: float) -> float:
    """Share of the bore's face that parallel rays at theta cross without lead
    (overlap of two equal circles shifted by w tan(theta))."""
    x = W * math.tan(math.radians(theta_deg)) / (2 * A)
    return 0.0 if x >= 1 else 2 / math.pi * (math.acos(x) - x * math.sqrt(1 - x * x))


def tilted_bore_closes_deg() -> float:
    """Tilt of a 2A-wide bore at which a ray NORMAL to the wall first meets lead."""
    return math.degrees(math.asin(2 * A / W))


def main():
    rows = [[f"{q/2:.1f}", f"{math.log10(through_hole(q/2)):.4f}", f"{math.log10(no_hole(q/2)):.4f}"]
            for q in range(0, 121)]
    write_csv("diagrams/data/ch57-pen.csv", ["deg", "hole", "wall"], rows)
    r = Report()
    r.line("Hole in the wall: numbers quoted in the lesson (theta = ray to bore axis)")
    clear = m.theta_clear_deg(A, W)
    r.kv("limit angle", clear, ".2f", "deg")
    r.kv("limit angle, bore half as wide", m.theta_clear_deg(A / 2, W), ".2f", "deg")
    r.kv("limit angle, 20 mm duct in 400 mm", m.theta_clear_deg(10.0, 400.0), ".2f", "deg")
    z1 = 2 * A / math.tan(math.radians(35))
    r.kv("axial run in air at 35 deg", z1, ".2f", "mm")
    r.kv("axial run in lead at 35 deg", W - z1, ".2f", "mm")
    r.kv("slant path in lead at 35 deg", (W - z1) / math.cos(math.radians(35)), ".2f", "mm")
    r.kv("lead mu at 364 keV", mu(E), ".4f", "1/cm")
    r.kv("364 keV line alone, T at 35 deg", math.exp(-mu(E) * m.min_wall_path_cm(A, W, 35)), ".3e")
    r.line()
    r.table(["ray deg", "lead mm", "T through hole", "T no hole", "ratio", "open share %"],
            [[th, 10 * m.min_wall_path_cm(A, W, th), through_hole(th), no_hole(th),
              through_hole(th) / no_hole(th), 100 * open_fraction(th)]
             for th in (0, 10, 20, 30, 35, 40, 45, 60)],
            [".0f", ".2f", ".3e", ".3e", ".2e", ".1f"])
    r.line()
    r.kv("solid angle of the open cone", 2 * math.pi * (1 - math.cos(math.radians(clear))), ".3f", "sr")
    r.kv("tilted bore: ray normal to the wall blocked from a tilt of", tilted_bore_closes_deg(), ".2f", "deg")
    r.save(c.out("fig_pen"))


if __name__ == "__main__":
    main()
