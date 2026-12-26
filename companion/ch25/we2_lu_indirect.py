"""WE 25-2 (N): Yb-176 -> Yb-177 -> Lu-177, specific activity and the Lu-177m
impurity (concept). Output: expected/we2_lu_indirect.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
from l_f_isomer import indirect_upper_bound, isomer_ratio


def main():
    sc = c.yb_scenario()
    a = c.yb_atoms(sc)
    net = c.yb_network(sc)
    n0 = [a["n176"], 0, 0, a["n174"], 0, 0]
    r = Report()
    r.line("WE 25-2: 1 g Yb (97 % Yb-176, 0.2 % Yb-174), 7 d in the trap")
    r.kv("Yb-176 atoms", a["n176"], ".4e")
    r.kv("capture rate of Yb-176", sc["r176"], ".4e", "1/s")
    r.kv("Yb-177 half-life", data.half_life("Yb-177", "h"), ".3f", "h")
    n = net.advance(n0, sc["t_irr"], True)
    lam = sc["lam177"]
    r.kv("Lu-177 activity at EOB", n[2] * lam / 1e9, ".2f", "GBq")
    r.kv("Yb-177 activity at EOB", n[1] * m.lam("Yb-177") / 1e9, ".2f", "GBq")
    r.kv("Yb-176 left", n[0] / a["n176"], ".5f")
    rows = []
    for h in (0, 24, 48, 72):
        z = net.advance(n, h * c.HOUR, False)
        a_lu = z[2] * lam
        sa = a_lu / c.yb_lutetium_mass_mg(z) / 1e9
        rows.append([h, a_lu / 1e9, z[5] / z[2], sa, c.sa_ratio_yb(z)])
    r.line()
    r.table(["t h", "A_Lu GBq", "175/177", "SA GBq/mg", "SA/SA_free"], rows,
            [".0f", ".2f", ".4f", ".5g", ".4f"])
    r.line("SA of the lutetium that a chemical separation would deliver;")
    r.line("mass from the real masses of Lu-177 and Lu-175")
    r.line()
    # compare with the direct route
    from we1_lu_direct import solve
    sc1, a1, n1, nd1, hand = solve()
    a_dir = n1[2] * sc1["lam177"] / 1e9
    a_ind = n[2] * lam / 1e9
    r.kv("direct route A at EOB (10 mg Lu)", a_dir, ".1f", "GBq")
    r.kv("Yb mass for the same activity", sc["mass_mg"] * a_dir / a_ind / 1e3,
         ".2f", "g")
    r.kv("ratio of target masses (Yb / Lu)", sc["mass_mg"] * a_dir / a_ind
         / sc1["mass_mg"], ".1f")
    s_lu, s_yb = c.xsd("Lu-176")[0], c.xsd("Yb-176")[0]
    r.kv(f"ratio of thermal cross sections {s_lu:g} / {s_yb:g}", s_lu / s_yb,
         ".1f")
    r.line()
    r.kv("isomer ratio, direct route (EOB)", isomer_ratio(7), ".2e")
    r.kv("isomer ratio, Yb route (upper bound)", indirect_upper_bound(), ".2e")
    r.line()
    r.line("Same Yb target with natural isotopic composition")
    sn = dict(sc, th176=data.abundance("Yb-176"), th174=data.abundance("Yb-174"))
    an = c.yb_atoms(sn)
    nn = c.yb_network(sn).advance([an["n176"], 0, 0, an["n174"], 0, 0], sn["t_irr"], True)
    nn = c.yb_network(sn).advance(nn, 3 * c.DAY, False)
    r.kv("Lu-177 A after 3 d", nn[2] * lam / 1e9, ".2f", "GBq")
    r.kv("Lu-175 atoms per Lu-177 atom", nn[5] / nn[2], ".2f")
    r.save("companion/ch25/expected/we2_lu_indirect.txt")


if __name__ == "__main__":
    main()
