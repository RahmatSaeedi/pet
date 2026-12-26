"""Lesson sec-ch36-e-dec: grace time of the pool. How long can the pool water
take the decay heat if nothing carries heat out of the building?
Two bounds of the same energy balance: all heat warms the water (time to
100 C), all heat evaporates water (fall of the level).  Histories: one Ch 14
cycle (the Chapter 22 basis and the published key), an equilibrium core
(tenths of the core with 1..10 cycles), the same with the full rack of spent
elements of Ch 22.  Output: expected/l_e_dec.txt"""
import numpy as np
from scipy import optimize
import common as c
from common import Report, data, m

DAY = 86400.0


# [start: solve]
def load_ch22_common():
    return c.load(22, "common")


def pool():
    c22 = load_ch22_common()
    pl = c22.ch22("pool")
    V, T0 = float(pl["volume_m3"]), float(pl["T0_C"])
    rho, cp = c22.water(T0, "rho"), c22.water(T0, "cp")
    sat = data.reg("water22.nist_saturation")
    i = int(np.argmin(np.abs(np.array(sat["T_C"]) - 100.0)))
    hfg = (sat["h_v"][i] - sat["h_l"][i]) * 1e3          # J/kg
    return dict(V=V, T0=T0, rho=rho, cp=cp, hfg=hfg,
                rho_b=sat["rho_l"][i], A=float(pl["surface_m2"]),
                above_core=float(pl["core_top_depth_m"]),
                UA=float(pl["UA_kW_K"]) * 1e3,
                Tb=c.a36("grace_time")["boil_T_C"])


def rack_power():
    """Full rack of spent elements, W (Chapter 22, taken constant)."""
    return c.text_number(22, "l_storage_b.txt", "total rack decay power") * 1e3


def core_ratio(t, kind="one"):
    """Core decay power over P0. 'one': one cycle. 'eq': equilibrium core,
    one tenth of the core has seen 1, 2 ... 10 cycles (linear in history)."""
    w = c.ch22()
    if kind == "one":
        return w.ratio(np.atleast_1d(np.asarray(t, float)))
    c22 = load_ch22_common()
    n = int(c22.ch22("storage")["cycles_in_core"])
    t = np.atleast_1d(np.asarray(t, float))
    return sum(w.ratio(t, c22.cycle_segments(k)) for k in range(1, n + 1)) / n


_T = np.concatenate(([0.0], np.logspace(-3, 8.3, 1200)))
_CUM = {}


def energy_curve(kind="one", rack=False, P0=None):
    """Cumulative decay energy (J) on the grid _T."""
    if kind not in _CUM:
        r = core_ratio(np.maximum(_T, 1e-3), kind)
        _CUM[kind] = np.concatenate(([0.0], np.cumsum(
            0.5 * (r[1:] + r[:-1]) * np.diff(_T))))
    E = _CUM[kind] * (P0 or c.P_NOM)
    return E + (rack_power() * _T if rack else 0.0)


def energy_at(t, kind="one", rack=False):
    return float(np.interp(t, _T, energy_curve(kind, rack)))


def time_for_energy(E_need, kind="one", rack=False, P0=None):
    E = energy_curve(kind, rack, P0)
    return None if E[-1] < E_need else float(np.interp(E_need, E, _T))


def time_for(E_need, t_hi=1.0e8):
    """One-cycle basis on Chapter 22's own energy(); the published key."""
    w = c.ch22()
    if w.energy(t_hi) < E_need:
        return None
    return optimize.brentq(lambda t: w.energy(t) - E_need, 1.0, t_hi, xtol=1.0)


def heat_needed(d, T_from=None):
    return d["rho"] * d["V"] * d["cp"] * (d["Tb"] - (T_from or d["T0"]))


def grace():
    d = pool()
    M = d["rho"] * d["V"]
    E_heat = heat_needed(d)
    E_tot = c.ch22().energy(1.0e8)
    left = max(E_tot - E_heat, 0.0)
    depth_boiled = left / (d["rho_b"] * d["A"] * d["hfg"])
    return d, M, E_heat, E_tot, depth_boiled, time_for(E_heat)


def with_loss(kind="one", rack=False):
    """Same pool with Chapter 22's teaching loss UA to a room at T0; explicit
    integration of M cp dT/dt = P(t) - UA (T - T0) on the fine grid."""
    d = pool()
    M, UA = d["rho"] * d["V"], d["UA"]
    E = energy_curve(kind, rack)
    k = UA / (M * d["cp"])
    th = np.zeros_like(_T)
    for i in range(1, len(_T)):
        h = _T[i] - _T[i - 1]
        q = (E[i] - E[i - 1]) / h / UA              # steady rise for this step
        th[i] = q + (th[i - 1] - q) * np.exp(-k * h)
    i = int(np.argmax(th))
    return UA, d["T0"] + float(th[i]), float(_T[i])
# [end: solve]


CASES = [("one cycle", "one", False), ("equilibrium core", "eq", False),
         ("one cycle + rack", "one", True), ("eq. core + rack", "eq", True)]


def main():
    d, M, Eh, Et, zb, t1 = grace()
    r = Report()
    r.kv("pool mass", M / 1e3, ".1f", "t")
    r.kv("energy per kelvin", M * d["cp"] / 1e6, ".0f", "MJ/K")
    r.kv("energy to heat 38 C -> 100 C", Eh / 1e9, ".2f", "GJ")
    r.kv("latent heat h_fg at 100 C", d["hfg"] / 1e6, ".3f", "MJ/kg")
    r.kv("water above the core top", d["above_core"], ".1f", "m")
    r.kv("rack of spent elements (Ch 22)", rack_power() / 1e3, ".2f", "kW")
    r.kv("time to 100 C, one cycle, Ch 22 energy()", t1 / DAY, ".1f", "d")
    r.kv("decay energy, one cycle, all times to 1e8 s", Et / 1e9, ".2f", "GJ")
    r.kv("energy left after heating, one cycle", (Et - Eh) / 1e9, ".2f", "GJ")
    r.kv("depth that energy could boil off", zb, ".3f", "m")
    r.line()
    rows = []
    for lab, k, rk in CASES:
        add = rack_power() if rk else 0.0
        P = [float(core_ratio(x, k)[0]) * c.P_NOM + add
             for x in (3600.0, DAY, 7 * DAY, 30 * DAY)]
        rows.append([lab] + [p / 1e3 for p in P])
    r.table(["power, kW", "1 h", "1 d", "7 d", "30 d"], rows,
            ["", ".1f", ".1f", ".1f", ".1f"])
    r.line()
    rows = []
    for lab, k, rk in CASES:
        E = [energy_at(x * DAY, k, rk) for x in (1, 7, 30)]
        rows.append([lab] + [e / 1e9 for e in E]
                    + [d["T0"] + e / (M * d["cp"]) for e in E]
                    + [time_for_energy(Eh, k, rk) / DAY])
    r.table(["case", "E1 GJ", "E7", "E30", "T1 C", "T7", "T30", "t100 d"],
            rows, ["", ".2f", ".2f", ".2f", ".1f", ".1f", ".1f", ".1f"])
    r.line("T30 above 100 means that boiling has started before day 30")
    r.line()
    rows = []
    for lab, k, rk in CASES:
        fall = [energy_at(x * DAY, k, rk) / d["hfg"] / d["rho_b"] / d["A"]
                for x in (1, 7, 30)]
        t1m = time_for_energy(Eh + d["rho_b"] * d["A"] * d["hfg"], k, rk)
        UA, Tm, tm = with_loss(k, rk)
        rows.append([lab] + fall + [t1m / DAY if t1m else float("inf"),
                                    Tm, tm / DAY])
    r.table(["case", "fall 1 d m", "7 d", "30 d", "heat, then 1 m", "Tmax C",
             "at d"], rows, ["", ".3f", ".3f", ".2f", ".0f", ".1f", ".1f"])
    r.line("fall: all decay heat evaporates water (h_fg at 100 C);")
    r.line("Tmax: with the teaching loss 0.8 kW/K and no level loss")
    r.line()
    for T in (38.0, 50.0, 70.0):
        a = time_for_energy(heat_needed(d, T), "one", False) / DAY
        b = time_for_energy(heat_needed(d, T), "eq", True) / DAY
        r.kv(f"from {T:.0f} C: one cycle; eq. core + rack", f"{a:.1f}; {b:.1f}", "", "d")
    for f in (1.0, 0.5, 0.25):
        b = time_for_energy(f * Eh, "eq", True) / DAY
        r.kv(f"water x {f:g}: eq. core + rack", b, ".1f", "d")
    r.save(c.out("l_e_dec"))


if __name__ == "__main__":
    main()
