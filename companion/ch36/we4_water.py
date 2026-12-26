"""WE 36-4: the bare spent element behind water. Photon rates in six energy
bands from Chapter 32 (one day of cooling); one representative energy per
band; mu of water without coherent scattering and the air kerma response
from Chapter 33.  Uncollided photons only: the scattered ones are added as
the infinite-medium buildup factor where Chapter 33's table reaches.
Output: expected/we4_water.txt"""
import math
import os
import numpy as np
import common as c
from common import Report, load

m33, c33 = load(33, "model"), load(33, "common")
ENERGIES = [0.15, 0.45, 0.75, 1.25, 1.6, 2.52]      # MeV, one per band


# [start: solve]
def bands():
    p = os.path.join(c.COMP, "ch32", "expected", "l_g_spent.txt")
    rows, on = [], False
    for ln in open(p, encoding="utf-8"):
        if ln.startswith("band MeV"):
            on = True
        elif on and ln[:1].isdigit():
            f = ln.split()
            rows.append((f[0], float(f[1])))
        elif on and not ln.strip():
            break
    return rows


def rates():
    w = m33.make_medium("water")
    out = []
    for (lab, S), E in zip(bands(), ENERGIES):
        k = float(m33.air_kerma_response(E)) * m33_mev() * 1e3 * 3600
        out.append((lab, E, S, float(w.mu(E)), S * k / (4 * math.pi * 1e4)))
    return out                                    # last: Gy/h at 1 m, bare


def m33_mev():
    return 1.602176634e-13


def buildup(E, X):
    if not 1.0 <= X <= 10.0:
        return float("nan")
    Es = [0.5, 1.0, 2.0]
    B = [math.log(float(c33.b_at(c33.load_case("water", e), X))) for e in Es]
    return math.exp(np.interp(math.log(min(max(E, 0.5), 2.0)), np.log(Es), B))
# [end: solve]


def main():
    r = Report()
    rs = rates()
    tot = sum(x[4] for x in rs)
    r.kv("sum of the six bands, bare, 1 m", tot, ".0f", "Gy/h")
    r.kv("Chapter 32 line sum", c.text_number(32, "l_g_spent.txt", "1 d", 4),
         ".0f", "Gy/h")
    r.line()
    for z in (100.0, 200.0, 300.0, 400.0):
        g = (100.0 / z) ** 2
        rows, s = [], 0.0
        for lab, E, S, mu, k in rs:
            u = k * g * math.exp(-mu * z)
            s += u
            rows.append([lab, E, mu, k, mu * z, u, buildup(E, mu * z)])
        r.line(f"distance {z / 100:.0f} m, all of it water")
        r.table(["band", "E", "mu 1/cm", "bare 1 m", "X", "through Gy/h", "B inf"],
                rows, ["", ".2f", ".4f", ".1f", ".2f", ".2e", ".1f"])
        r.kv("  air, same distance", tot * g, ".3g", "Gy/h")
        r.kv("  uncollided through water", s, ".3g", "Gy/h")
        r.kv("  share of the photons above 1.5 MeV",
             sum(x[5] for x in rows[4:]) / s, ".2f")
        r.line()
    r.save(c.out("we4_water"))


if __name__ == "__main__":
    main()
