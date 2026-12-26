"""WE 1-6 (E): which constraint binds first - scanner, tracer, staff or
referrals - as the demand of WE 1-5 grows over ten years.

Capacities in patients per day (eq-ch01-utilization):
  referrals  = demand / work days (what arrives; binds while it is smallest)
  scanners   = capacity_per_day with 2 scanners (and 3 after expansion)
  staff      = technologists x patients per technologist
  tracer     = FDG patients one day of cyclotron runs can serve, converted to
               all-tracer patients with the FDG share of the need
For each supply resource: the first year the P50 and the P90 demand would
exceed it with no expansion, and its utilization in year 10 with 3 scanners.
"""
from __future__ import annotations

import numpy as np

import inputs
from inputs import data, model
from homayoun.report import Report
import we2_batches
import we5_mc


# [start: solve]
def solve():
    wd = data.reg("campus.work_days")
    per_scanner = model.capacity_per_day(1, data.reg("pet.day_hours"),
                                         data.reg("pet.availability"),
                                         data.reg("pet.slot_min"))
    _, n = we5_mc.simulate(1)
    p10, p50, p90, _, _ = we5_mc.summary(n, 0, 0)
    staff = (data.reg("pet.technologists")
             * data.reg("pet.patients_per_technologist"))
    n_fdg, _, _, _, _, two = we2_batches.solve()
    eob_per_patient = sum(p[4] for p in two) / n_fdg
    fdg_patients = (data.reg("cyclotron.f18_runs_per_day_max")
                    * data.reg("cyclotron.f18_max_eob_GBq") / eob_per_patient)
    P = data.reg("campus.catchment_population")
    share = (sum(v for _, v in model.epi_scans(P, inputs.fdg_indications()))
             / sum(v for _, v in model.epi_scans(P, inputs.indications())))
    caps = {"scanners (2)": per_scanner * data.reg("pet.scanners"),
            "staff": staff,
            "tracer": fdg_patients / share}
    cap3 = per_scanner * data.reg("pet.scanners_expansion")

    def first_year(series, cap):
        k = np.nonzero(series / wd > cap)[0]
        return int(k[0]) + 1 if k.size else None

    table = []
    for name, c in caps.items():
        table.append((name, c, first_year(p50, c), first_year(p90, c)))
    year10 = {"scanners (3)": p50[-1] / wd / cap3,
              "staff": p50[-1] / wd / staff,
              "tracer": p50[-1] / wd / caps["tracer"]}
    year10_p90 = {"scanners (3)": p90[-1] / wd / cap3,
                  "staff": p90[-1] / wd / staff,
                  "tracer": p90[-1] / wd / caps["tracer"]}
    return p50 / wd, p90 / wd, eob_per_patient, table, year10, year10_p90
# [end: solve]


def main():
    d50, d90, eob_pp, table, y10, y10_90 = solve()
    r = Report()
    r.line("Referrals (patients per day) from WE 1-5:")
    r.line("  year    " + "".join(f"{k:6d}" for k in range(1, 11)))
    r.line("  P50     " + "".join(f"{v:6.1f}" for v in d50))
    r.line("  P90     " + "".join(f"{v:6.1f}" for v in d90))
    r.line()
    r.kv("EOB activity per FDG patient", eob_pp, ".2f", "GBq")
    r.line()
    r.line("Supply resources, no expansion: first year demand exceeds them")
    tab = [[n, c, str(y50 or "never"), str(y90 or "never")]
           for n, c, y50, y90 in table]
    r.table(["resource", "patients/d", "P50 year", "P90 year"], tab,
            ["s", ".0f", "s", "s"])
    rho_p = data.reg("ch01_teaching.planned_utilization")       # A-000
    cap_p = rho_p * table[0][1]
    y50 = next((k + 1 for k, v in enumerate(d50) if v > cap_p), None)
    y90 = next((k + 1 for k, v in enumerate(d90) if v > cap_p), None)
    r.kv(f"scanners (2) at planned rho* = {rho_p:g}", cap_p, ".1f", "patients/d")
    r.kv("  first year above it, P50 / P90", f"{y50} / {y90}")
    few = ((data.reg("pet.technologists") - 1)
           * data.reg("pet.patients_per_technologist"))
    f50 = next((k + 1 for k, v in enumerate(d50) if v > few), None)
    f90 = next((k + 1 for k, v in enumerate(d90) if v > few), None)
    r.kv("staff after one of them leaves", few, ".0f", "patients/d")
    r.kv("  first year demand above it, P50 / P90", f"{f50} / {f90}")
    r.line()
    r.line("Year 10 with 3 scanners: utilization rho = demand / capacity")
    tab = [[n, y10[n], y10_90.get(n, float("nan"))] for n in y10]
    r.table(["resource", "rho P50", "rho P90"], tab, ["s", ".2f", ".2f"])
    r.save("companion/ch01/expected/we6_constraints.txt")


if __name__ == "__main__":
    main()
