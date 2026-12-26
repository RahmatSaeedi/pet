"""WE 1-1 (E): annual PET scan need of the fictional catchment, three ways.

1. epidemiology (eq-ch01-epi), per indication;
2. capacity of the opening scanner fleet (eq-ch01-capacity);
3. population benchmark (eq-ch01-bench), low/mid/high.
"""
from __future__ import annotations

import inputs
from inputs import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    P = data.reg("campus.catchment_population")
    rows = model.epi_scans(P, inputs.indications())
    fdg = {i.name for i in inputs.fdg_indications()}
    n_fdg = sum(v for k, v in rows if k in fdg)
    n_all = sum(v for _, v in rows)
    per_day = model.capacity_per_day(
        data.reg("pet.scanners"), data.reg("pet.day_hours"),
        data.reg("pet.availability"), data.reg("pet.slot_min"))
    cap_year = per_day * data.reg("campus.work_days")
    # IAEA HHS No. 11: scanners per million x planning scans per scanner
    per_scanner = data.reg("epi.scans_per_scanner")
    bench = [s * per_scanner * P / 1e6
             for s in data.reg("epi.scanners_per_million")]
    return P, rows, fdg, n_fdg, n_all, per_day, cap_year, bench
# [end: solve]


def news():
    """The need when both scenarios of the register come true together."""
    sc = data.reg("ch01_teaching.scenarios")
    change = {**sc["theranostics_boom"], **sc["dementia_therapy"]}
    P = data.reg("campus.catchment_population")
    base = tot = 0.0
    rows = []
    for i in inputs.indications():
        fm, nm = change.get(i.name, (1.0, 1.0))
        a = P / 1e5 * i.incidence_per_1e5
        f, n = min(1.0, fm * i.pet_fraction), nm * i.scans_per_patient
        v0, v1 = a * i.pet_fraction * i.scans_per_patient, a * f * n
        base, tot = base + v0, tot + v1
        if i.name in change:
            rows.append([i.name, f, n, v0, v1])
    return base, rows, tot


def main():
    P, rows, fdg, n_fdg, n_all, per_day, cap_year, bench = solve()
    r = Report()
    r.line(f"Catchment population P = {P / 1e6:.1f} million")
    r.line()
    r.line("1) Epidemiology: N = P/1e5 * I * f * n")
    tab = []
    for (k, v), ind in zip(rows, inputs.indications()):
        tab.append([k + (" *" if k in fdg else ""), ind.incidence_per_1e5,
                    ind.pet_fraction, ind.scans_per_patient, v])
    r.table(["indication", "I/1e5", "f", "n", "scans/a"], tab,
            ["s", ".0f", ".2f", ".1f", ".0f"])
    r.kv("FDG indications (*)", n_fdg, ".0f", "scans/a")
    r.kv("all indications", n_all, ".0f", "scans/a")
    r.kv("FDG share of the need", 100 * n_fdg / n_all, ".1f", "%")
    r.line()
    r.line("2) Capacity of the opening fleet")
    r.kv("patients per day", per_day, "d")
    r.kv("scans per year", cap_year, ".0f", "scans/a")
    r.kv("need / capacity", n_all / cap_year, ".2f")
    r.line()
    r.line("3) Population benchmark: scanners per million x 2000 scans")
    r.line("   (initial / developed low / developed high)")
    r.kv("scans per year", " / ".join(f"{b:.0f}" for b in bench))
    r.kv("epidemiology / benchmark initial", n_all / bench[0], ".2f")
    r.kv("epidemiology / benchmark dev. high", n_all / bench[2], ".2f")
    r.line()
    r.line("Observed use in four OECD countries (exams per 1000, 2024)")
    rates = data.reg("epi.oecd_exams_per_1000")
    names = ["Romania", "Spain", "France", "Denmark"]
    r.table(["country", "per 1000", "scans/a at P"],
            [[c, x, x * P / 1000] for c, x in zip(names, rates)],
            ["s", ".1f", ".0f"])
    r.kv("epidemiology need, per 1000", 1000 * n_all / P, ".2f")
    low, near, high = data.reg("epi_benchmarks.oecd_2024_range_per_1000")
    r.line("Lowest, nearest to our need, and highest of the reported countries")
    r.kv("Colombia / Finland / Denmark", f"{low:g} / {near:g} / {high:g}", "s", "per 1000")
    r.kv("  highest over lowest", high / low, ".0f")
    r.line()
    r.line("Two pieces of news (register: scenarios): rows that change")
    base, rows_n, tot = news()
    r.table(["indication", "f", "n", "before", "after"], rows_n,
            ["s", ".2f", ".2f", ".0f", ".0f"])
    r.kv("need with both", tot, ".0f", "scans/a")
    r.kv("  over the need of today", tot / base, ".3f")
    r.kv("  FDG share", 100 * n_fdg / tot, ".1f", "%")
    cap3 = cap_year / data.reg("pet.scanners") * data.reg("pet.scanners_expansion")
    r.kv("  over the capacity of two / three scanners",
         f"{tot / cap_year:.2f} / {tot / cap3:.2f}")
    r.save("companion/ch01/expected/we1_demand.txt")


if __name__ == "__main__":
    main()
