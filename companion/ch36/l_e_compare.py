"""Lesson sec-ch36-e-power: the same balance for other water-to-power ratios,
in seconds of full power, and against a published pool calculation
(Park et al., KNS 2013: 5 MW pool reactor).  Output: expected/l_e_compare.txt"""
import numpy as np
import common as c
from common import Report, data
import l_e_dec as ld

DAY = 86400.0


# [start: solve]
def fps_time(fps, kind="one"):
    """Time at which the core has released fps seconds of full power."""
    return ld.time_for_energy(fps * c.P_NOM, kind)


def power_reactor():
    a = c.a36("water_per_power")
    d = ld.pool()
    q = a["t_per_MW"]                                     # t per MW = kg/kW
    w_sens = q * 1e3 * d["cp"] * (d["Tb"] - d["T0"]) / 1e6      # s of full power
    w_lat = q * 1e3 * d["hfg"] / 1e6
    return q, w_sens, w_lat


def published():
    p = c.a36("kns2013")
    d = ld.pool()
    P = p["power_MW"] * 1e6 * p["factor"]
    c22 = ld.load_ch22_common()
    cp = c22.water(75.0, "cp")
    rho = c22.water(50.0, "rho")
    E1 = p["S1_m3"] * rho * cp * 50.0
    E2 = p["S2_m3"] * rho * cp * 50.0
    t1 = [ld.time_for_energy(E1, k, False, P) / 3600 for k in ("one", "eq")]
    t2 = E2 / (p["spent_kW"] * 1e3) / DAY
    # the same balance after 30 years of uninterrupted operation
    r30 = c.ch22().ratio(np.maximum(ld._T, 1e-3), [(30 * 3.156e7, 1.0)])
    e30 = np.concatenate(([0.0], np.cumsum(
        0.5 * (r30[1:] + r30[:-1]) * np.diff(ld._T)))) * P
    t1.append(float(np.interp(E1, e30, ld._T)) / 3600)
    t1.append(float(np.interp(p["S1_h"] * 3600, ld._T, e30)) / E1)
    L1 = p["L1_m3"] * d["rho_b"] * d["hfg"]
    t3 = [time_with_const(L1, k, P, p["spent_kW"] * 1e3) / DAY for k in ("one", "eq")]
    return E1, E2, L1, t1, t2, t3


def time_with_const(E, kind, P, q):
    """Latent stage of the paper: starts at shutdown (its table neglects the
    sensible stage), core plus constant spent-fuel heat."""
    curve = ld.energy_curve(kind, False, P) + q * ld._T
    return float(np.interp(E, curve, ld._T))
# [end: solve]


def main():
    r = Report()
    d, M, Eh, Et, zb, t1 = ld.grace()
    r.kv("pool water per power", M / 1e3 / (c.P_NOM / 1e6), ".1f", "t/MW")
    r.kv("pool heat capacity to 100 C", Eh / c.P_NOM, ".0f", "s of full power")
    rows = [[lab, ld.energy_at(t) / c.P_NOM] for lab, t in
            (("1 min", 60.0), ("10 min", 600.0), ("1 h", 3600.0), ("1 d", DAY),
             ("7 d", 7 * DAY), ("30 d", 30 * DAY), ("121.4 d", 121.4 * DAY))]
    r.table(["after shutdown", "decay energy, s of full power"], rows, ["", ".1f"])
    q, s, l = power_reactor()
    r.line()
    r.kv("large power reactor, coolant per power (c)", q, ".2f", "t/MW")
    r.kv("same water ratio, pool over coolant", M / 1e3 / 10 / q, ".0f")
    r.kv("38 to 100 C would take", s, ".1f", "s of full power")
    r.kv("  reached after", fps_time(s) / 60, ".0f", "min")
    r.kv("boiling ALL of it takes, in addition", l, ".0f", "s of full power")
    r.kv("  heating and boiling all, reached after", fps_time(s + l) / 3600, ".1f", "h")
    r.kv("pool of the same t/MW at 3000 MW", M / 1e3 * 300, ".0f", "t")
    Ts = (np.log(ld.energy_at(30 * DAY) / ld.energy_at(DAY)) / np.log(30))
    r.kv("local exponent of E(t), 1 to 30 d", Ts, ".3f")
    Ts = (np.log(ld.energy_at(DAY) / ld.energy_at(60)) / np.log(1440))
    r.kv("local exponent of E(t), 1 min to 1 d", Ts, ".3f")
    r.kv("time ratio, pool over power reactor", t1 / fps_time(s), ".0f")
    r.line()
    E1, E2, L1, a, b, l1 = published()
    p = c.a36("kns2013")
    r.line("published 5 MW pool (Park et al. 2013) against this balance")
    r.kv("S1 energy, 50 to 100 C", E1 / 1e9, ".2f", "GJ")
    r.kv("  this book, one cycle and equilibrium core", f"{a[0]:.1f}, {a[1]:.1f}", "", "h")
    r.kv("  30 years without a stop", a[2], ".1f", "h")
    r.kv("  published", p["S1_h"], ".1f", "h")
    r.kv("  our 30-year heat at that hour / S1 energy", a[3], ".3f")
    r.kv("S2 with constant spent-fuel heat", b, ".2f", "d")
    r.kv("  published", p["S2_d"], ".1f", "d")
    r.kv("L1 latent, one cycle and equilibrium core", f"{l1[0]:.1f}, {l1[1]:.1f}", "", "d")
    r.kv("  published", p["L1_d"], ".0f", "d")
    r.save(c.out("l_e_compare"))


if __name__ == "__main__":
    main()
