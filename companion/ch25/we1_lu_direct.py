"""WE 25-1 (A/N): Lu-177 by the direct route with target and product
burn-out in the flux trap. Output: expected/we1_lu_direct.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def solve(sigma177=None, position="trap"):
    sc = c.lu_direct(position, sigma177)
    a = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * c.HOUR
    nd = net.advance(n, t_del, False)
    lam = sc["lam177"]
    # hand model: constant-coefficient two-step, p, b, a
    p = sc["r176"] * (1 - sc["bm"])
    b = sc["r176"]
    aa = lam + sc["burn"]
    hand = float(m.two_step(a["n176"], p, b, aa, sc["t_irr"])) * lam
    return sc, a, n, nd, hand
# [end: solve]


def main():
    sc, a, n, nd, hand = solve()
    lam = sc["lam177"]
    r = Report()
    r.line("WE 25-1: 10 mg Lu (60 % Lu-176), 7 d in the trap, burn-out on")
    r.kv("Lu-176 atoms", a["n176"], ".4e")
    r.kv("Lu-175 atoms", a["n175"], ".4e")
    r.kv("phi_th (hand-over key anl.bol.phi_th.trap_vol_avg)",
         sc["p"]["phi_th"], ".4e")
    r.kv("f", sc["p"]["f"], ".0f")
    r.kv("g(311.15 K)", sc["g"], ".4f")
    r.kv("R176 = g s0 phi_th + I0 phi_th/f", sc["r176"], ".4e", "1/s")
    r.kv("burn-out sigma phi_th of Lu-177", sc["burn"], ".4e", "1/s")
    r.kv("lambda of Lu-177", lam, ".4e", "1/s")
    r.line()
    r.kv("hand model (two-step) A at EOB", hand / 1e12, ".4f", "TBq")
    r.kv("full network A at EOB", n[2] * lam / 1e12, ".4f", "TBq")
    r.kv("difference network / hand", n[2] * lam / hand - 1, "+.4f")
    r.kv("A at delivery (+60 h)", nd[2] * lam / 1e12, ".4f", "TBq")
    r.kv("Lu-176 left", n[1] / a["n176"], ".4f")
    r.kv("Lu-175 turned into Lu-176", (a["n175"] - n[0]) / a["n176"], ".5f")
    r.kv("A(177m) at EOB", n[3] * sc["lam177m"] / 1e9, ".3f", "GBq")
    r.kv("A(177m)/A(177) at EOB", n[3] * sc["lam177m"] / (n[2] * lam), ".3e")
    r.line()
    s0 = solve(sigma177=0.0)
    s_half = solve(sigma177=0.5 * sc["sigma177"])
    s_two = solve(sigma177=2.0 * sc["sigma177"])
    plain = float(m.simple_growth(sc["r176"] * (1 - sc["bm"]), a["n176"], lam,
                                  sc["t_irr"])) * lam
    r.line("Sensitivity of the EOB activity (TBq)")
    r.table(["case", "A EOB TBq", "vs base %"],
            [["Lu-177 burn-out x0", s0[2][2] * lam / 1e12, 100 * (s0[2][2] / n[2] - 1)],
             ["x0.5", s_half[2][2] * lam / 1e12, 100 * (s_half[2][2] / n[2] - 1)],
             ["x1 (1000 b)", n[2] * lam / 1e12, 0.0],
             ["x2", s_two[2][2] * lam / 1e12, 100 * (s_two[2][2] / n[2] - 1)],
             ["Ch 3 growth (constant target)", plain / 1e12, 100 * (plain / (n[2] * lam) - 1)]],
            ["s", ".4f", "+.1f"])
    core = solve(position="core")
    r.kv("same target in the core position: A EOB", core[2][2] * lam / 1e12, ".4f", "TBq")
    r.kv("core / trap", core[2][2] / n[2], ".4f")
    r.save("companion/ch25/expected/we1_lu_direct.txt")


if __name__ == "__main__":
    main()
