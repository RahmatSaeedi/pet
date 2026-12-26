"""WE 36-1 (G): map the book's results to the three safety functions.
Every value is read by name from the owner chapter's program or hand-over.
Output: expected/we1_functions.txt"""
import numpy as np
import common as c
from common import Report, data, m
import l_c_functions as lf
import l_c_hazard as hz


# [start: solve]
def mapping():
    D = c.beta_eff()
    n, dec = lf.scram_table([0.0, 10.0, 3600.0])
    w = c.ch22()
    d1h = float(w.ratio(np.array([3600.0]))[0])
    k1 = hz.bare_element(1.0)
    return [
        ("reactivity", "benchmark scram worth", 10.0 * D, "dk/k", "12, 13"),
        ("reactivity", "fission power, 10 s after scram", n[1], "P/P0", "12"),
        ("heat removal", "decay power at shutdown", dec[0], "P/P0", "22"),
        ("heat removal", "decay power at 1 h", d1h, "P/P0", "22"),
        ("confinement", "barrier count in the chain",
         float(len(c.a36("barrier_escape"))), "-", "36"),
        ("shielding", "bare element air kerma, 1 m", k1, "Gy/h", "32, 35"),
    ]
# [end: solve]


def main():
    r = Report()
    r.table(["function", "quantity", "value", "unit", "owner ch"],
            [[a, b, v, u, o] for a, b, v, u, o in mapping()],
            ["s", "s", ".5g", "s", "s"])
    r.save(c.out("we1_functions"))


if __name__ == "__main__":
    main()
