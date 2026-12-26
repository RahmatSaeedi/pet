"""Lesson sec-ch36-f-single: the single failure criterion on the four
control rods of the HRR model of Chapter 11. Remaining worth when each rod
fails to insert, exact (Chapter 11's perturbation model, tuned to the ANL
four-rod worth) against simple subtraction. Output: expected/l_f_single.txt"""
import common as c
from common import Report, m


# [start: solve]
def stuck_rod():
    w11 = c.load(11, "we6_rods")
    c11 = c.load(11, "common")
    s, target, x, stored, allp, singles = w11.solve()
    beta = c11.R("hrr.beta_eff")
    keys = [f"cfe{rc}" for rc in c11.find("C")]
    all4 = allp["exact"] / beta                      # negative, dollars
    single = [sg[2] / beta for sg in singles]
    rows = []
    for k, sg in zip(keys, single):
        rest = [q for q in keys if q != k]
        three = c11.model.perturb(s, w11.rods_in(rest))["exact"] / beta
        rows.append((k, sg, three, all4 - sg))
    return all4, rows
# [end: solve]


def main():
    all4, rows = stuck_rod()
    r = Report()
    r.kv("all four rods, exact (ANL-tuned model)", -all4, ".2f", "$")
    r.line()
    r.table(["rod fails", "its own worth $", "three left $", "subtraction $"],
            [[k, -a, -b, -d] for k, a, b, d in rows],
            ["s", ".2f", ".2f", ".2f"])
    r.line()
    worst = max(rows, key=lambda t: -t[1])
    r.kv("largest single worth (the failure to test)", -worst[1], ".2f", "$")
    r.kv("three left / four (base: four)", worst[2] / all4, ".3f")
    r.kv("subtraction / exact three (base: exact three)",
         worst[3] / worst[2], ".3f")
    r.kv("subtraction over-states by (base: exact three)",
         100 * (worst[3] / worst[2] - 1), ".1f", "%")
    r.save(c.out("l_f_single"))


if __name__ == "__main__":
    main()
