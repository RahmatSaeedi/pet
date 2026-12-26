"""WE 36-3 (G): graded approach, cyclotron against reactor: the ladder and
the cyclotron on three yardsticks, in decades. Output: expected/we3_graded.txt"""
import math
import common as c
from common import Report
import l_d_graded as lg
import l_d_index as li


# [start: solve]
def decades():
    lad = lg.ladder()
    d = li.compare()
    rows = [("HRR over low (power)", lad["HRR"]["P"] / lad["low"]["P"]),
            ("reference over HRR (power)", lad["ref"]["P"] / lad["HRR"]["P"]),
            ("HRR I-131 over cyclotron (activity)", d["A_I"] / d["A_cyc"]),
            ("HRR I-131 over cyclotron (yardstick)", d["K_I"] / d["K_cyc"]),
            ("HRR Mo-99 over cyclotron (yardstick)", d["K_Mo"] / d["K_cyc"])]
    return [(a, x, math.log10(x)) for a, x in rows]
# [end: solve]


def main():
    r = Report()
    r.table(["comparison", "ratio", "decades"],
            [[a, x, y] for a, x, y in decades()], ["s", ".3e", ".2f"])
    r.save(c.out("we3_graded"))


if __name__ == "__main__":
    main()
