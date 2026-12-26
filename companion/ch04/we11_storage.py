"""WE 4-11 (A): Lu-177m impurity growth (preview of Chapter 30) and the
decay-in-storage time of chain waste (preview of Chapter 55).

Part 1: in the direct route Lu-176(n,g) some Lu-177m is made with the
Lu-177. Both decay freely after EOB; the impurity ratio grows as
exp((l177 - l177m) t). The EOB ratio is a teaching value (A-067).
Part 2: the time for a waste item to fall to a teaching fraction of its
initial activity (A-068; not a clearance level). A chain in equilibrium
decays with the PARENT's half-life, so the parent sets the storage time.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report


def lam_d(name):
    return inputs.lam_of(name, "d")


# [start: solve]
def solve():
    l, lm = lam_d("Lu-177"), lam_d("Lu-177m")
    r0 = data.reg("chains04.lu177m_ratio_eob")
    use = data.reg("chains04.lu177_use_days")
    ratios = [(d, float(model.ratio_growth(r0, l, lm, d)))
              for d in (0, 7, use, 28, 60)]
    t_equal = model.time_to_ratio(r0, 1.0, l, lm)      # impurity = product
    f = data.reg("chains04.storage_fraction")
    lg, lmo = lam_d("Ge-68"), lam_d("Mo-99")
    k = model.equilibrium_ratio(lmo, lam_d("Tc-99m"), inputs.b_mo_tc())
    l82, l85 = lam_d("Sr-82"), lam_d("Sr-85")
    r85 = data.reg("gen_sr82.sr85_ratio_cal")
    b_it = inputs.br("Lu-177m", "IT")
    # Lu-177m also feeds Lu-177 (IT): the fed part is a two-member term
    k_it = model.equilibrium_ratio(lm, l, b_it)
    a_p_use = math.exp(-l * use) + k_it * r0 * (math.exp(-lm * use)
                                                 - math.exp(-l * use))
    a_m_use = r0 * math.exp(-lm * use)               # waste made at use day
    items = {
        "Lu-177, pure": ([1.0], [l]),
        "Lu-177 + Lu-177m (EOB ratio)": model.fed_amplitudes(1.0, r0, l, lm,
                                                             b_it),
        "same, waste made at use day": model.fed_amplitudes(a_p_use, a_m_use,
                                                            l, lm, b_it),
        # columns in equilibrium: daughter follows the parent's decay
        "Ge-68/Ga-68 column": ([1.0, 1.0], [lg, lg]),
        "Mo-99/Tc-99m column": ([1.0, k], [lmo, lmo]),
        "Sr-82/Sr-85 column, day 60": (
            [2 * math.exp(-l82 * 60), r85 * math.exp(-l85 * 60)],
            [l82, l85]),
    }
    cases = {name: (model.storage_time(a, ls, f),
                    model.storage_time(a, ls, f / 100))
             for name, (a, ls) in items.items()}
    return r0, ratios, t_equal, f, cases
# [end: solve]


def main():
    r0, ratios, t_eq, f, cases = solve()
    r = Report()
    r.kv("Lu-177m/Lu-177 activity ratio at EOB", r0, ".1e")
    r.kv("ratio growth rate", lam_d("Lu-177") - lam_d("Lu-177m"), ".5f", "1/d")
    r.table(["days after EOB", "A(Lu-177m)/A(Lu-177)", "growth"],
            [[d, x, x / r0] for d, x in ratios], ["d", ".2e", ".2f"])
    r.kv("impurity activity = product at", t_eq, ".0f", "d")
    r.line()
    r.line(f"Storage to {f:.0e} of the initial activity:")
    r.table(["waste item", "days", "years", "days at f/100"],
            [[k, v, v / 365.25, w] for k, (v, w) in cases.items()],
            ["s", ".0f", ".2f", ".0f"])
    r.save("companion/ch04/expected/we11_storage.txt")


if __name__ == "__main__":
    main()
