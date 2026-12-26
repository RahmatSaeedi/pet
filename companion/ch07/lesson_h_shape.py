"""Lesson h-shape: mean values of the bare fundamental shapes (closed
forms) and the peak-to-average flux of the HRR-size cylinder (R 22.72 cm,
H 60 cm) when the flux vanishes d cm beyond every face."""
from __future__ import annotations

from common import data
import lib_h
from homayoun.report import Report

D_CM = [0.0, 2.0, 4.0, 8.0, 12.0]


# [start: solve]
def solve():
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10      # mm -> cm
    means = [("slab cos", lib_h.mean_cos_slab()),
             ("disc J0", lib_h.mean_j0_disc()),
             ("sphere sin(u)/u", lib_h.mean_sinc_sphere())]
    rows = [(d, *lib_h.fcyl_peak_to_average(r, h, d)) for d in D_CM]
    return r, h, means, rows
# [end: solve]


def anl_compare(rows):
    """ANL BOL thermal fluxes (TECDOC-233 F-1 Table 11): core average,
    trap centre axial average and midplane, against the bare-shape
    estimate peak = Q(d = 8) x core average."""
    f = data.reg("hrr_anl.flux_leu_bol")
    core, axavg, mid = f[3], f[5], f[6]
    q8 = [x for x in rows if x[0] == 8.0][0]
    return core, axavg, mid, q8[3] * core, 1.0 / q8[2]


def main():
    r_cm, h_cm, means, rows = solve()
    r = Report()
    r.line("Mean over the bare body / value at the centre")
    for name, m in means:
        r.kv(f"{name}: mean, peak/mean", f"{m:.4f}, {1 / m:.4f}")
    r.line()
    r.kv("HRR-size cylinder R, H", f"{r_cm:.2f} cm, {h_cm:.0f} cm")
    r.table(["d cm", "Q radial", "Q axial", "Q total"],
            [list(x) for x in rows], [".1f", ".4f", ".4f", ".4f"])
    core, axavg, mid, est, ax8 = anl_compare(rows)
    r.line()
    r.line("ANL benchmark, thermal flux at BOL (1/(cm2 s))")
    r.kv("core average", core, ".4e")
    r.kv("bare-shape peak, Q(d=8) x average", est, ".4e")
    r.kv("trap centre, midplane", mid, ".4e")
    r.kv("trap centre / core average", mid / core, ".3f")
    r.kv("ANL axial avg/midplane (chopped cos)", axavg / mid, ".4f")
    r.kv("convention check sin(y)/y, d = 8 cm", ax8, ".4f")
    r.save("companion/ch07/expected/lesson_h_shape.txt")


if __name__ == "__main__":
    main()
