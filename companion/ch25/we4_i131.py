"""WE 25-4 (A): I-131 by the Te-130 indirect route (in-pile parent -> daughter
with an isomer branch). Output: expected/we4_i131.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def i131_eob(T_d, position="trap", sigma_i=None, teo2_g=None):
    sc = c.te_scenario(position, sigma_i)
    if teo2_g is not None:
        sc["teo2_g"] = teo2_g
    net = c.te_network(sc)
    n0 = [c.te_atoms(sc), 0, 0, 0]
    n = net.advance(n0, T_d * c.DAY, True)
    return sc, net, n
# [end: solve]


def main():
    sc, net, n = i131_eob(5.0)
    r = Report()
    r.line("WE 25-4: 1 g natural TeO2, 5 d in the trap")
    r.kv("Te-130 abundance", data.abundance("Te-130"), ".4f")
    r.kv("molar mass TeO2", m.element_weight("Te") + 2 * m.element_weight("O"),
         ".3f", "g/mol")
    r.kv("Te-130 atoms", c.te_atoms(sc), ".4e")
    r.kv("capture rate per atom", sc["r130"], ".4e", "1/s")
    r.kv("isomer fraction f", sc["fm"], ".3f")
    lam = sc["lam_i"]
    r.kv("I-131 activity at EOB", n[3] * lam / 1e9, ".3f", "GBq")
    plain = float(m.simple_growth(sc["r130"], c.te_atoms(sc), lam, sc["t_irr"])) * lam
    r.kv("hand model: p n0 (1-e^{-lam T}) (constant target)", plain / 1e9, ".3f",
         "GBq")
    r.kv("network / hand", n[3] * lam / plain, ".4f")
    r.kv("Te-131 + Te-131m atoms still to decay / I-131", (n[1] + n[2]) / n[3],
         ".4f")
    r.line()
    no_burn = i131_eob(5.0, sigma_i=0.0)[2]
    r.kv("I-131 burn-out sigma phi / lambda", sc["burn_i"] / lam, ".4f")
    r.kv("loss of I-131 from burn-out at 5 d", 100 * (1 - n[3] / no_burn[3]),
         ".2f", "%")
    r.line()
    rows = []
    for T in (3, 5, 7, 14, 28):
        s, net2, nn = i131_eob(T)
        dv = net2.advance(nn, (data.reg("ch25.delivery")["cool_h"]
                               + data.reg("ch25.delivery")["ship_h"]) * c.HOUR, False)
        rows.append([T, nn[3] * lam / 1e9, dv[3] * lam / 1e9,
                     nn[3] * lam / 1e9 / (1 - math.exp(-lam * T * c.DAY))])
    r.table(["T d", "A EOB GBq", "A deliv GBq", "saturation GBq"], rows,
            [".0f", ".3f", ".3f", ".3f"])
    r.line("saturation = A_EOB / (1 - exp(-lam T)), the constant-target level")
    r.line()
    core = i131_eob(5.0, "core")[2]
    r.kv("core position: A at EOB", core[3] * lam / 1e9, ".3f", "GBq")
    r.kv("core / trap", core[3] / n[3], ".4f")
    r.kv("T* of A/(T+tau), tau = 1 d", m.optimum_simple_rate(lam, c.DAY) / c.DAY,
         ".3f", "d")
    r.save("companion/ch25/expected/we4_i131.txt")


if __name__ == "__main__":
    main()
