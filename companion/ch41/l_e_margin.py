"""Lesson sec-ch41-e-margin: stacking margins. Arithmetic, root-sum-square and the
correlated case are ONE family indexed by the correlation rho; a Monte Carlo of the same
family agrees with it and so cannot test the assumption (D-913(c)) (A-808).
Output: expected/l_e_margin.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("margin_stack")
    n, s = v["n_factors"], v["sigma_each"]
    r = Report()
    r.line("95 % value of a product of six log-normal factors, sigma = 0.10 each")
    r.kv("arithmetic stack: every factor at its 95 %", m.stack_arith(n, s), ".4f")
    r.kv("root-sum-square (rho = 0)", m.stack_rss(n, s), ".4f")
    r.line()
    # [start: solve]
    r.line("rho    closed form   Monte Carlo    se(MC)   (MC-closed)/se     n")
    for rho in v["rho_values"]:
        cf = m.stack_corr(n, s, rho)
        q, se, ns = m.stack_mc(n, s, rho, v["mc_samples"],
                               v["mc_seed"] + int(100 * rho), v["quantile"])
        r.line(f"{rho:4.2f}{cf:14.4f}{q:14.4f}{se:10.4f}"
               f"{(q - cf) / se:14.2f}{ns:10d}")
    # [end: solve]
    r.line()
    r.kv("rho that makes the closed form equal the arithmetic stack", 1.0, ".2f")
    cf0, cf1 = m.stack_corr(n, s, 0.0), m.stack_corr(n, s, 1.0)
    r.kv("ratio arithmetic / RSS", cf1 / cf0, ".4f")
    r.kv("ratio of the logs, ln(arith)/ln(RSS)", __import__("math").log(cf1) / __import__("math").log(cf0), ".4f")
    r.kv("sqrt(n)", n ** 0.5, ".4f")
    qz, sez, _ = m.stack_mc(n, s, 0.0, v["mc_samples"], v["mc_seed"], v["quantile"])
    r.kv("MC at rho = 0 minus closed form at rho = 0.5", qz - m.stack_corr(n, s, 0.5), ".4f")
    r.kv("... in standard errors of that MC", (qz - m.stack_corr(n, s, 0.5)) / sez, ".1f")
    r.save("companion/ch41/expected/l_e_margin.txt")


if __name__ == "__main__":
    main()
