"""WE 25-3 (A): Cu-64 by Cu-63(n,g), Zn-64(n,p) and the cyclotron route
(Chapter 3 numbers quoted). Output: expected/we3_cu64.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def routes():
    cu = c.cu_scenario("trap")
    core = c.cu_scenario("core")
    lam = cu["lam64"]
    t = cu["t_irr"]
    n63 = (cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu")
           * data.abundance("Cu-63"))
    ntot = cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu")
    n_ng = float(m.two_step(n63, cu["r63"], cu["r63"], lam, t))
    nzn = (cu["zn_mg"] * 1e-3 * c.NA / m.element_weight("Zn")
           * data.abundance("Zn-64"))
    n_np = float(m.two_step(nzn, core["r_np"], core["r_np"], lam, t))
    return cu, core, n63, ntot, n_ng, nzn, n_np
# [end: solve]


def main():
    cu, core, n63, ntot, n_ng, nzn, n_np = routes()
    lam = cu["lam64"]
    r = Report()
    free = c.sa_free_gbq_per_mg("Cu-64")
    r.line("WE 25-3: Cu-64, 2 d irradiation")
    r.kv("Cu-64 carrier-free SA", free, ".5g", "GBq/mg")
    r.line()
    r.line("(a) Cu-63(n,g): 100 mg natural Cu, trap")
    r.kv("rate per Cu-63 atom", cu["r63"], ".4e", "1/s")
    r.kv("Cu-64 activity at EOB", n_ng * lam / 1e9, ".3f", "GBq")
    sa_ng = n_ng * lam / 1e9 / cu["cu_mg"]
    r.kv("SA of the copper", sa_ng, ".4f", "GBq/mg")
    r.kv("SA / SA_free", sa_ng / free, ".3e")
    r.kv("stable Cu atoms per Cu-64 atom", ntot / n_ng - 1, ".4g")
    r.kv("burn-out bound: sigma 1000 b / lambda", c.r_burn(1000.0) / lam, ".4f")
    r.line()
    r.line("(b) Zn-64(n,p): 1 g natural Zn, core (fast flux, group 1)")
    r.kv("fast flux used (upper bound)", core["fast"], ".4e", "n/(cm2 s)")
    r.kv("sigma, fission-averaged", c.PCT_ZN64_NP_MB, ".2f", "mb")
    r.kv("rate per Zn-64 atom", core["r_np"], ".4e", "1/s")
    r.kv("Cu-64 activity at EOB", n_np * lam / 1e9, ".3f", "GBq")
    rows = []
    for ppm in (0, 1, 10, 100):
        n_cu = ppm * 1e-6 * core["zn_mg"] * 1e-3 * c.NA / m.element_weight("Cu")
        frac = n_np / (n_np + n_cu)
        rows.append([ppm, n_cu, frac, frac])
    r.table(["Cu ppm in Zn", "stable Cu atoms", "Cu-64 fraction", "SA/SA_free"],
            [[x[0], x[1], x[2], x[3]] for x in rows], [".0f", ".3e", ".4f", ".4f"])
    r.line("SA/SA_free = atom fraction of Cu-64 among the copper atoms")
    r.line()
    r.line("(c) thermal capture rate ratio, per target atom")
    r.kv("trap Cu-63(n,g) / core Zn-64(n,p)", cu["r63"] / core["r_np"], ".1f")
    r.kv("per mg of element (abundance and weight)",
         cu["r63"] * data.abundance("Cu-63") / m.element_weight("Cu")
         / (core["r_np"] * data.abundance("Zn-64") / m.element_weight("Zn")), ".1f")
    r.line()
    r.line("(d) cyclotron route, quoted from Chapter 3")
    r.kv("stable Cu-63 per Cu-64 atom (12 to 9 MeV)", 0.0970, ".4f")
    r.kv("SA / SA_free = 1/(1 + 0.097)", 1 / 1.097, ".4f")
    r.kv("Cu-64 purity among Cu at EOB, 95 % Ni-64", 0.92736, ".5f")
    r.line("yield per microampere-hour belongs to the cyclotron chapters")
    r.save("companion/ch25/expected/we3_cu64.txt")


if __name__ == "__main__":
    main()
