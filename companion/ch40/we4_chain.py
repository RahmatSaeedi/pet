"""WE 40-4: which leaf can break the claim? The claim is about the technologist
of design studio V: with seven patients a day and three measures the dose of a
year stays below the teaching constraint of 3 mSv. Numbers read from Chapter 35.
Output: expected/we4_chain.txt"""
import common as c
from common import Report, m


def analyse():
    k = lambda s: c.kv(35, "ds5_dose", s)              # noqa: E731
    dose, cons = 2.45, 3.0
    return dict(dose=dose, cons=cons, rate=k("patient this much stronger gives 3 mSv"),
                time=k("all times this much longer give 3 mSv"),
                measured=k("measured over model"),
                strong=k("three measures with that rate at the patient"),
                patients=cons / dose)


def main():
    a = analyse()
    r = Report()
    r.line("WE 40-4: factor that brings the dose from 2.45 to 3 mSv/a")
    # [start: solve]
    r.kv("rate at the patient", a["rate"], ".2f")
    r.kv("all times", a["time"], ".2f")
    r.kv("number of patients", a["patients"], ".2f")
    r.kv("  patients a day", 7 * a["patients"], ".1f")
    r.kv("measured rate over model", a["measured"], ".2f")
    r.kv("dose with the measured rate", a["strong"], ".2f")
    # [end: solve]
    r.line("three links, only for ordering")
    r.kv("product 0.95, 0.90, 0.60", m.chain_product([.95, .90, .60]), ".3f")
    r.kv("bound", m.chain_bonferroni([.95, .90, .60]), ".3f")
    r.kv("product with 0.60 raised to 0.90", m.chain_product([.95, .90, .90]), ".3f")
    r.kv("product with 0.95 raised to 0.99", m.chain_product([.99, .90, .60]), ".3f")
    r.save("companion/ch40/expected/we4_chain.txt")


if __name__ == "__main__":
    main()
