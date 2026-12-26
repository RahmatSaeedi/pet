"""The opening puzzle: the outlet pipe of the paper reactor (N-16) and a small
steel bolt that left the graphite row a year ago. Which one is stronger two
minutes after the reactor stops, and which gives more in total?"""
import math

import common as c
import l_e_struct as st
from scipy.integrate import quad

d = "companion/ch32/expected/"
PIPE0 = c.printed(d + "l_d3_pipe.txt", "  kerma there")          # uGy/h
LAM = c.lam("N-16")
COOL = float(c.reg("bolt")["cooling_d"]) * 86400.0


def pipe(t):
    return PIPE0 * math.exp(-LAM * t)


def bolt(t):
    return sum(st.bolt_kerma(COOL + t).values())


def main():
    r = c.Report()
    r.kv("pipe, reactor running", PIPE0, ".4e", "uGy/h at 1 m")
    r.kv("bolt, a year after it came out", bolt(0), ".4e", "uGy/h at 1 m")
    for k, v in st.bolt_kerma(COOL).items():
        r.kv("  of it " + k, v, ".3e")
    r.kv("pipe / bolt", PIPE0 / bolt(0), ".0f")
    r.kv("time until they are equal", math.log(PIPE0 / bolt(0)) / LAM, ".1f", "s")
    yr = 365.25 * 86400
    rows = [[lab, pipe(t), bolt(t)] for lab, t in
            (("0", 0), ("1 min", 60), ("2 min", 120), ("10 min", 600), ("1 a", yr), ("10 a", 10 * yr), ("30 a", 30 * yr))]
    r.table(["after the stop", "pipe uGy/h", "bolt uGy/h"], rows, ["", ".3e", ".3e"])
    r.line()
    r.kv("total after the stop, pipe", PIPE0 / LAM / 3600, ".1f", "uGy")
    tot = sum(v / c.lam(k) / 3600 for k, v in st.bolt_kerma(COOL).items())
    num = quad(lambda y: bolt(y * yr) * 8766, 0, 400, limit=300)[0]
    r.kv("total after the stop, bolt", tot, ".4e", "uGy")
    r.kv("  same by numerical integration", num, ".4e", "uGy")
    r.kv("bolt / pipe in total", tot / (PIPE0 / LAM / 3600), ".3e")
    r.kv("mean life N-16", 1 / LAM, ".2f", "s")
    r.kv("mean life Co-60", 1 / c.lam("Co-60") / yr, ".2f", "a")
    r.kv("hours of running for the bolt's total", tot / PIPE0, ".1f", "h")
    r.line()
    r.line("the same with other fast fluxes for Mn-54, and with a tenth of the cobalt")
    rows = []
    ks = st.bolt_kerma(COOL)
    for lab, fx, co in (("band low", st.ff["band"][0], 1.0), ("band high", st.ff["band"][1], 1.0),
                        ("Co x 0.1, low", st.ff["band"][0], 0.1), ("Co x 0.1", st.ff["central"], 0.1),
                        ("Co x 0.1, high", st.ff["band"][1], 0.1)):
        k = dict(ks, **{"Mn-54": st.bolt_kerma(COOL, fx)["Mn-54"], "Co-60": ks["Co-60"] * co})
        rows.append([lab, sum(k.values()), math.log(PIPE0 / sum(k.values())) / LAM,
                     sum(v / c.lam(q) / 3600 for q, v in k.items()),
                     sum(v / c.lam(q) / 3600 for q, v in k.items()) / (PIPE0 / LAM / 3600)])
    r.table(["case", "uGy/h", "equal after s", "total uGy", "bolt/pipe total"], rows, ["", ".1f", ".1f", ".3e", ".0f"])
    r.save(c.out("l_puzzle"))


if __name__ == "__main__":
    main()
