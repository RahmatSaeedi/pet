"""Chapter 10 (v4) lesson outputs for groups h and i (flux trap).

  lesson_hi_decomp.txt  trap-centre thermal flux split into the part fed by
                        the fast flux and the deficit drained by the fuel,
                        for the trap radii of lesson_h_size.txt
  lesson_hi_power.txt   order-of-magnitude anchor of the fuel-average
                        thermal flux from the reactor power (fresh and
                        29.29 % fuel), against the ANL core average

Inputs: register values (tag b) and the outputs of lessons.py.
"""
from __future__ import annotations

import math

from scipy.special import i0

import lessons
from common import (bz2, data, fuel, hrr_solve, model, position_area,
                    trap_radius_one_position, water)
from homayoun.report import Report


# [start: decomp]
def decomp(rows):
    """phi2(0) = s_r phi1e / I0(k1 rt) - (s_r phi1e - phi2e) / I0(k2 rt)
    (eq-ch10-trap-centre) for rows (rt, phi1e, phi2e, phi2 centre FV)."""
    w = model.with_transverse(water(), bz2())
    k1, k2, sr = model.reflector_params(w)
    out = []
    for rt, p1e, p2e, fv in rows:
        fed = sr * p1e / i0(k1 * rt)
        deficit = (sr * p1e - p2e) / i0(k2 * rt)
        out.append((rt, i0(k1 * rt), i0(k2 * rt), fed, deficit,
                    fed - deficit, fv))
    return out
# [end: decomp]


def lesson_decomp():
    rows = [(r[0], r[1], r[2], r[3]) for r in lessons.size_scan()]
    r = Report()
    r.line("Trap centre phi2 = fed part - deficit part (eq-ch10-trap-centre),")
    r.line("fluxes relative to the fuel-average phi2 of the benchmark trap")
    r.table(["r_t cm", "I0(k1 rt)", "I0(k2 rt)", "fed", "deficit",
             "centre", "centre FV"],
            [list(x) for x in decomp(rows)],
            [".3f", ".4f", ".4f", ".3f", ".3f", ".3f", ".3f"])
    r.save("companion/ch10/expected/lesson_hi_decomp.txt")


def lesson_size_in():
    """Inputs of the hand calculation in h-size: trap-wall fluxes."""
    r = Report()
    r.line("Trap-wall fluxes from the solver, relative to the fuel-average")
    r.line("phi2 with the benchmark trap (fixed power)")
    r.table(["r_t cm", "phi1 wall", "phi2 wall"],
            [[x[0], x[1], x[2]] for x in lessons.size_scan()],
            [".3f", ".3f", ".3f"])
    r.save("companion/ch10/expected/lesson_hi_size_in.txt")


def lesson_be():
    """Water trap against a beryllium-filled trap (EIR Be constants):
    k and centre thermal flux, relative to the fuel-average phi2 of the
    benchmark water trap (fixed power)."""
    from common import beryllium
    _, ref = hrr_solve(trap_radius_one_position())
    unit = ref["phi2_fuel"]
    rows = []
    for rt in (4.456, 8.0, 12.0, 15.0):
        _, mw = hrr_solve(rt)
        _, mb = hrr_solve(rt, trap=beryllium())
        rows.append([rt, mw["k"], mw["phi2_centre"] / unit, mb["k"],
                     mb["phi2_centre"] / unit])
    r = Report()
    r.line("Trap filled with water or beryllium: k and centre phi2")
    r.table(["r_t cm", "k water", "centre water", "k Be", "centre Be"],
            rows, [".3f", ".5f", ".3f", ".5f", ".3f"])
    r.save("companion/ch10/expected/lesson_hi_be.txt")


def lesson_power():
    p = data.reg("hrr.power") * 1e6                     # W
    fpj = data.reg("hrr.fissions_per_joule")
    n_el = data.reg("hrr.n_standard") + data.reg("hrr.n_control")
    vol = n_el * position_area() * data.reg("hrr.active_height") / 10.0
    nu = data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]
    nu = nu["value"]
    rate = p * fpj / vol                                # fissions/cm3/s
    rt = trap_radius_one_position()
    r = Report()
    r.line("Fuel-average phi2 from the power (order of magnitude)")
    r.kv("fissions per second", p * fpj, ".3e", "1/s")
    r.kv("fuel volume (25 positions x 60 cm)", vol, ".0f", "cm3")
    r.kv("fission rate density", rate, ".3e", "1/(cm3 s)")
    r.kv("neutrons per fission (U-235, thermal)", nu, ".4f")
    rows = []
    for row in ("bu0", "bu29"):
        f = fuel(row)
        _, m = hrr_solve(rt, fuel_mat=f)
        ratio = m["phi1_fuel"] / m["phi2_fuel"]
        phi2 = nu * rate / (f.nSf1 * ratio + f.nSf2)
        rows.append([row, ratio, f.nSf1 * ratio + f.nSf2, phi2])
    r.table(["fuel", "phi1/phi2", "nuSf1 r + nuSf2", "phi2 n/cm2/s"],
            rows, ["s", ".3f", ".5f", ".3e"])
    r.kv("ANL core average phi2 (20 % BOL)",
         data.reg("hrr_anl.flux_leu_bol")[3], ".4e", "n/cm2/s")
    r.save("companion/ch10/expected/lesson_hi_power.txt")


def main():
    lesson_size_in()
    lesson_be()
    lesson_decomp()
    lesson_power()


if __name__ == "__main__":
    main()
