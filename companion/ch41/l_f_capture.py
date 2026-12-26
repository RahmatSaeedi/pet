"""Lesson sec-ch41-f-capture: two independent reviewers and the Lincoln-Petersen estimate of
how many defects exist, and the bias when reviewers find the same easy defects (A-812).
Simulation; the true count is known by construction. Output: expected/l_f_capture.txt"""
import random
import common as c
from common import Report, m


def main():
    v = c.reg("capture")
    r = Report()
    r.line("two reviewers, N = 100 true defects, e1 = 0.6, e2 = 0.5")
    r.kv("trials per row", v["trials"], "d")
    r.line()
    # [start: solve]
    r.line("cv of difficulty  mean n1  mean n2  mean m   mean N_hat"
           "  se(N_hat)  bias")
    for cv in v["het_cv"]:
        rng = random.Random(v["seed"] + int(10 * cv))
        est, a, b, mm = [], 0.0, 0.0, 0.0
        for _ in range(v["trials"]):
            n1, n2, k = m.capture_trial(v["N_true"], v["e1"], v["e2"], cv, rng)
            est.append(m.chapman(n1, n2, k))
            a, b, mm = a + n1, b + n2, mm + k
        T = v["trials"]
        mean = sum(est) / T
        sd = (sum((x - mean) ** 2 for x in est) / (T - 1)) ** 0.5
        r.line(f"{cv:12.1f}{a / T:11.1f}{b / T:9.1f}{mm / T:8.1f}"
               f"{mean:12.2f}{sd / T ** 0.5:11.3f}"
               f"{mean - v['N_true']:8.2f}")
    # [end: solve]
    r.line()
    r.kv("hand check, one pair of counts: n1=60 n2=50 m=30", m.lincoln_petersen(60, 50, 30), ".1f")
    r.kv("same, Chapman form", m.chapman(60, 50, 30), ".2f")
    r.save("companion/ch41/expected/l_f_capture.txt")


if __name__ == "__main__":
    main()
