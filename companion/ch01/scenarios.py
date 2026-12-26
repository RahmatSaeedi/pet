"""Chapter 1 lesson: three discrete demand scenarios against the central need.

Each scenario changes named inputs of the epidemiological need (eq-ch01-epi);
multipliers are teaching values (tag c) chosen to show the method:
  theranostics boom : prostate f x2 and n x1.5; NET f x1.25
  dementia therapy  : dementia f x5
  long-axial-FOV    : no change in scans; FDG administered activity x0.5
                      (changes A_EOB, not the scan count)
"""
from __future__ import annotations

import inputs
from inputs import data, model
from homayoun.report import Report
import we2_batches

_S = data.reg("ch01_teaching.scenarios")                 # A-019
SCENARIOS = {
    "theranostics boom": {k: tuple(v) for k, v in _S["theranostics_boom"].items()},
    "dementia therapy": {k: tuple(v) for k, v in _S["dementia_therapy"].items()},
}


def need(changes):
    P = data.reg("campus.catchment_population")
    out = []
    for i in inputs.indications():
        fm, nm = changes.get(i.name, (1.0, 1.0))
        out.append(model.Indication(i.name, i.incidence_per_1e5,
                                    min(1.0, i.pet_fraction * fm),
                                    i.scans_per_patient * nm))
    return sum(v for _, v in model.epi_scans(P, out))


# [start: solve]
def solve():
    base = need({})
    rows = [("central", base, 1.0)]
    for name, ch in SCENARIOS.items():
        v = need(ch)
        rows.append((name, v, v / base))
    # long-axial-FOV: the batch activity scales with the administered activity
    _, _, _, _, _, two = we2_batches.solve()
    eob = sum(p[4] for p in two)
    return rows, eob, _S["lafov_activity_factor"] * eob
# [end: solve]


def main():
    rows, eob, eob_lafov = solve()
    r = Report()
    r.line("Need (scans per year) under three scenarios")
    r.line()
    r.table(["scenario", "scans/a", "x central"], [list(x) for x in rows],
            ["s", ".0f", ".2f"])
    r.line()
    r.line("Long-axial-FOV scanners at half the administered activity:")
    r.kv("campus A_EOB, two batches, today", eob, ".1f", "GBq")
    r.kv("campus A_EOB, half activity", eob_lafov, ".1f", "GBq")
    r.line()
    short, usual = data.reg("ch01_teaching.lafov_acquisition_min")
    slot = data.reg("pet.slot_min") - (usual - short)
    n = model.capacity_per_day(1, data.reg("pet.day_hours"), data.reg("pet.availability"), slot)
    r.line("Or the same activity and a shorter acquisition (slot = 45 - gain):")
    r.kv("acquisition, long / usual scanner", f"{short:g} / {usual:g}", "s", "min")
    r.kv("slot", slot, ".1f", "min")
    r.kv("patients a day, one scanner / two", f"{n} / {2 * n}", "s")
    r.save("companion/ch01/expected/scenarios.txt")


if __name__ == "__main__":
    main()
