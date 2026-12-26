"""WE 36-8 (N): how the unprotected peak depends on the feedback scale;
fitted exponent p in peak ~ scale^(-p) from the runs (Nordheim-Fuchs
predicts p = 1). Output: expected/we8_feedback.txt"""
import numpy as np
import common as c
from common import Report
import l_f_selflimit as lf


# [start: solve]
def fit():
    scales = [s for s in c.a36("protected_ramp")["feedback_scales"] if s > 0]
    P = [lf.run(s)["Ppk"] / 1e6 for s in scales]
    p, ln_a = np.polyfit(np.log(scales), np.log(P), 1)
    pair = [np.log(P[i + 1] / P[i]) / np.log(scales[i + 1] / scales[i])
            for i in range(len(scales) - 1)]
    return scales, P, -p, pair
# [end: solve]


def main():
    s, P, p, pair = fit()
    r = Report()
    r.table(["scale", "peak MW"], [[a, b] for a, b in zip(s, P)],
            [".2f", ".1f"])
    r.line()
    r.kv("fitted exponent p (peak ~ scale^-p)", p, ".3f")
    for i, x in enumerate(pair):
        r.kv(f"local exponent {s[i]} to {s[i+1]}", -x, ".3f")
    r.save(c.out("we8_feedback"))


if __name__ == "__main__":
    main()
