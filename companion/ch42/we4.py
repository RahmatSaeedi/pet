"""WE 42-4 (A): aircraft-crash frequency by the four-factor method, by hand, for a smaller building."""
from __future__ import annotations

import math

import common as c
import model as m
from l_aircraft import impact_frequency

Report = c.Report
A = c.AC
L, W, H, D = 40.0, 30.0, 10.0, 8.0


def main():
    r = Report()
    b, cot, sk = A["span_ga_m"], A["cot_phi"], A["skid_ga_m"]
    R = math.hypot(L, W)
    terms = [(b + R) * (H * cot + sk), 2 * L * W * b / R, L * W]
    a = m.effective_area(L, W, H, b, cot, sk)
    r.line(f"building {L:.0f} x {W:.0f} x {H:.0f} m, diagonal {R:.0f} m; light aircraft, span {b:.0f} m, skid {sk:.0f} m")
    r.line(f"  (b+R)(H cot + S) = {terms[0]:.0f}, wings {terms[1]:.0f}, footprint {terms[2]:.0f}: A = {a:.0f} m2")
    rho, kap = A["ap_rho_km"], A["ap_kappa"]
    f = lambda d: kap * math.exp(-d / rho) / rho / (2 * math.pi * d)
    for d in (D, A["ga_dist_km"]):
        C = impact_frequency(A["ga_moves"], A["ga_p"], f(d), a)
        r.line(f"airfield at {d:.0f} km: f = {f(d):.3e} /km2, C = {C:.3e} per year")
    r.line(f"ratio of the two distances' frequencies: {f(D) / f(A['ga_dist_km']):.2f}")
    c.publish(we4=[a, f(D), impact_frequency(A["ga_moves"], A["ga_p"], f(D), a), f(D) / f(A["ga_dist_km"])])
    r.save(c.out("we4"))


if __name__ == "__main__":
    main()
