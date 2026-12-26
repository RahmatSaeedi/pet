"""Lesson h-filter: the exponential integrals E_n(tau) behind the isotropic
transmission 2 E3(tau) of a cadmium cover, and a hand check of the 1 mm
cover at 0.5 eV: the Cd-113 single-level capture (0 K line, ENDF/B-VIII.0
level at 0.1787 eV) times the Cd-113 abundance plus the bound scattering of
the element (Sears 1992), and the beam and isotropic transmissions there."""
from __future__ import annotations

import math

import numpy as np
from scipy.special import expn

import inputs as inp
from inputs import model as m
from homayoun import data
from homayoun.report import Report


# [start: solve]
def cd_sigma_at(e_ev: float) -> tuple[float, float]:
    """Capture per Cd-113 atom (b, first level only, 0 K) and total per Cd
    atom (abundance x capture + element bound scattering)."""
    r = inp.resonances("Cd-113")
    row = next(x for x in r["rows"] if x[0] > 0)
    cap = float(m.doppler_capture(np.array([e_ev]), [row], r["awr"], r["spin"],
                                  0.0)[0])
    s_el = float(inp.element("Cd")["sigma_s_bound"])
    tot = data.abundance("Cd-113") * cap + s_el
    return cap, tot


def solve():
    taus = [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
    rows = []
    for t in taus:
        e1 = float(expn(1, t)) if t > 0 else float("inf")
        e2, e3 = float(expn(2, t)), float(expn(3, t))
        rows.append((t, e1, e2, e3, math.exp(-t), 2.0 * e3))
    n_cd = m.number_density(inp.density("Cd"), inp.atomic_weight("Cd"))
    t_cm = inp.reg("cdratio06.cd_thickness_mm") / 10.0
    cap, tot = cd_sigma_at(0.5)
    tau = n_cd * tot * m.BARN * t_cm
    return rows, dict(n_cd=n_cd, t_cm=t_cm, cap=cap, tot=tot, tau=tau,
                      beam=math.exp(-tau), iso=2.0 * float(expn(3, tau)))
# [end: solve]


def main():
    rows, s = solve()
    r = Report()
    r.line("Exponential integrals E_n(tau) = int_1^inf exp(-tau t) t^-n dt")
    r.line()
    r.table(["tau", "E1", "E2", "E3", "exp(-tau)", "2 E3"],
            [list(x) for x in rows], [".1f"] + [".4e"] * 5)
    r.line("E1(0) is infinite; E2(0) = 1, E3(0) = 1/2")
    r.line()
    r.line("1 mm Cd cover at 0.5 eV (first Cd-113 level only, 0 K)")
    r.kv("Cd atoms per cm3", s["n_cd"], ".4e")
    r.kv("capture per Cd-113 atom", s["cap"], ".4g", "b")
    r.kv("total per Cd atom (abund. x cap + scat.)", s["tot"], ".4g", "b")
    r.kv("optical thickness tau", s["tau"], ".4f")
    r.kv("beam transmission exp(-tau)", s["beam"], ".4f")
    r.kv("isotropic transmission 2 E3(tau)", s["iso"], ".4f")
    r.save("companion/ch06/expected/lesson_ghi_en.txt")


if __name__ == "__main__":
    main()
