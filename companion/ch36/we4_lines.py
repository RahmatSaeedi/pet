"""WE 36-4, check: the spent element behind water line by line. Chapter 32's
nuclide inventory of one element after one day (same history, same line
data), every photon line attenuated with Chapter 33's mu; uncollided only.
Slow (the inventory is integrated again). Output: expected/we4_lines.txt"""
import math
import numpy as np
import common as c
from common import Report, load, data


# [start: solve]
def lines():
    c22, m22, c32, m32 = (load(22, "common"), load(22, "model"),
                          load(32, "common"), load(32, "model"))
    m33, c33 = load(33, "model"), load(33, "common")
    w = m33.make_medium("water")
    net = c22.network()
    share = c.text_number(32, "l_g_spent.txt", "one element's power share")
    seg = c22.cycle_segments(int(c22.ch22("storage")["cycles_in_core"]), frac=share)
    N0 = m22.history_inventory(net, c22.mix_hrr(), seg)
    N = m22._ode(net, N0, (0.0, 86400.0), [86400.0])[:, -1] * c.fission_rate()
    nuc, out = c32.nuc(), []
    for i, n in enumerate(net.names):
        if n not in nuc:
            continue
        for E_keV, y in nuc[n]["lines"]:
            E = E_keV / 1e3
            if E < 0.03:
                continue
            k = float(m33.air_kerma_response(E)) * 1.602176634e-13 * 1e3 * 3600
            out.append((n, E, net.lam[i] * N[i] * y * k / (4 * math.pi * 1e4),
                        float(w.mu(E))))
    return out
# [end: solve]


def main():
    ls = lines()
    r = Report()
    bare = sum(x[2] for x in ls)
    r.kv("line sum, bare, 1 m", bare, ".0f", "Gy/h")
    for z in (100.0, 200.0, 300.0, 400.0):
        t = [(n, E, k * (100 / z) ** 2 * math.exp(-mu * z)) for n, E, k, mu in ls]
        s = sum(x[2] for x in t)
        la = sum(x[2] for x in t if x[0] == "La-140")
        r.kv(f"uncollided through {z / 100:.0f} m of water", s, ".3g", "Gy/h")
        r.kv("  share of La-140", la / s, ".2f")
    r.save(c.out("we4_lines"))


if __name__ == "__main__":
    main()
