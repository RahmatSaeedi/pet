"""Chapter 9 lesson f: first-flight escape probability of an isolated slab,
E3 form (exact for a slab) versus the Wigner rational approximation and a Bell-corrected
form (A-166), and the lattice escape with the ANL Dancoff factor."""
from __future__ import annotations

from common import model, reg
from homayoun.report import Report

TAUS = [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]


# [start: solve]
def solve():
    bell = reg("ch09.bell_factors")[1]
    dancoff = reg("hrr_lattice.dancoff_anl")
    rows = []
    for t in TAUS:
        x = 2.0 * t                                  # Sigma * mean chord
        exact = float(model.p_escape_slab(t))
        wigner = 1.0 / (1.0 + x)
        bellf = bell / (bell + x)
        # lattice: escape cross section a(1-C)/(lbar(1+(a-1)C)) per Sigma*lbar
        se = model.sigma_escape(1.0, dancoff, bell)
        lattice = se / (x + se)
        rows.append((t, exact, wigner, bellf, lattice))
    return bell, dancoff, rows
# [end: solve]


def main():
    bell, c, rows = solve()
    r = Report()
    r.line(f"Slab of optical thickness T = Sigma t; mean chord 2t; a = {bell}, "
           f"C = {c}")
    r.table(["T", "E3 form", "Wigner", "Bell", "lattice"],
            [list(x) for x in rows], [".2f", ".4f", ".4f", ".4f", ".4f"])
    r.save("companion/ch09/expected/escape.txt")


if __name__ == "__main__":
    main()
