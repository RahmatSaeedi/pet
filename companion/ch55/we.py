"""The six worked examples of Chapter 55: a second, invented site, not the running case."""
import math

import common as c
import model as m

D, H, YR = c.DAY, c.HOUR, c.YR


def main():
    V = {}
    r = c.Report()
    r.line("WE 55-1: a bag of I-131 waste, 8 kg, 40 MBq")
    T = c.T("I-131")
    C = 40e6 / 8000
    n = math.log2(C / c.L1)
    f = 1 + 1.645 * math.hypot(0.15, 0.10)
    r.kv("per gram", C, ".4g", "Bq/g")
    r.kv("half-life", T / D, ".3f", "d")
    r.kv("half-lives", n, ".3f")
    r.kv("time", n * T / D, ".2f", "d")
    r.kv("until the reading allows it", (n + math.log2(f)) * T / D, ".2f", "d")
    r.kv("margin", math.log2(f) * T / D, ".2f", "d")
    r.kv("mass measured 4 kg: time", (n + 1) * T / D, ".1f", "d")
    r.save(c.out("we1"))
    r = c.Report()
    r.line("WE 55-2: a tank for I-131 rinse water, 5 MBq and 60 L a day, 10 d")
    Tf = 10 * D
    S = 5e6 / D
    A = m.tank_activity_filling(S, T, Tf)
    vol = 600.0
    r.kv("S", S, ".2f", "Bq/s")
    r.kv("ceiling", S / m.lam(T) / 1e6, ".2f", "MBq")
    r.kv("fill / half-life", Tf / T, ".3f")
    r.kv("A at closing", A / 1e6, ".2f", "MBq")
    r.kv("sent in", 50.0, ".0f", "MBq")
    r.kv("per litre", A / vol, ".4g", "Bq/L")
    t = m.time_to_level(T, A / vol, c.LL)
    r.kv("half-lives", t / T, ".3f")
    r.kv("hold", t / D, ".1f", "d")
    r.kv("tanks", m.n_tanks(t, Tf), "d")
    r.kv("hold if all came at the end", m.time_to_level(T, 5e7 / vol, c.LL) / D, ".1f", "d")
    r.save(c.out("we2"))
    r = c.Report()
    r.line("WE 55-3: what one year brings")
    v = 6 * 40 * 48
    r.kv("dry waste, loose", v / 1e3, ".2f", "m3")
    r.kv("mass at 0.10 kg/L", v * 0.10, ".0f", "kg")
    r.kv("drums, loose", v / 160, ".1f")
    r.kv("drums, VRF 3", v / 3 / 160, ".1f")
    r.kv("water", 60 * 6 * 48 / 1e3, ".1f", "m3")
    r.kv("tank fillings of 600 L", 60 * 6 * 48 / 600, ".1f")
    r.kv("generators, 1 in use, 12 months", 1.0, ".1f")
    r.save(c.out("we3"))
    r = c.Report()
    r.line("WE 55-4: a rack of 240 places with one core kept free (25)")
    N = c.ELEMENTS_A
    r.kv("elements a year", N, ".2f")
    r.kv("usable places", 240 - 25, "d")
    r.kv("years", (240 - 25) / N, ".1f", "a")
    r.kv("years, nothing kept free", 240 / N, ".1f", "a")
    r.kv("elements at half the rate: years", 2 * 215 / N, ".1f", "a")
    r.kv("heat of ten years' elements (Chapter 22)", c.RACK_KW, ".2f", "kW")
    r.save(c.out("we4"))
    r = c.Report()
    r.line("WE 55-5: a generator of 1.11 GBq, retired after 12 months, 1.5 kg")
    TG = c.T("Ge-68")
    A = 1.11e9 * m.factor(TG, YR)
    r.kv("fraction", m.factor(TG, YR), ".4f")
    r.kv("activity", A / 1e6, ".0f", "MBq")
    r.kv("per gram", A / 1500, ".4g", "Bq/g")
    n = math.log2(A / 1500 / c.L1)
    r.kv("half-lives", n, ".2f")
    r.kv("time", n * TG / YR, ".1f", "a")
    r.kv("after five years: per gram", A / 1500 * m.factor(TG, 5 * YR), ".4g", "Bq/g")
    r.kv("after five years: share", m.factor(TG, 5 * YR), ".2e")
    r.kv("Ga-68 given its own level: time", (n + 1) * TG / YR, ".1f", "a")
    r.kv("body 15 kg: time", math.log2(A / 15000) * TG / YR, ".1f", "a")
    r.save(c.out("we5"))
    r = c.Report()
    r.line("WE 55-6: Cu-64 target waste with Co-57 and Co-58")
    X = c.CU
    conc = {"Cu-64": X["cu64_Bq_g"], "Co-57": X["cu64_Bq_g"] * X["co57_rel"], "Co-58": X["cu64_Bq_g"] * X["co58_rel"]}
    lim = {k: c.L1 for k in conc}
    Ts = {k: c.T(k) for k in conc}
    for k in conc:
        t = m.time_to_level(Ts[k], conc[k], c.L1)
        r.kv(f"{k}: start, alone", conc[k], ".4g", f"Bq/g, {t / D:.4g} d, {t / Ts[k]:.2f} T")
    t = m.mix_time(conc, lim, Ts)
    r.kv("mixture", t / D, ".1f", "d")
    r.kv("parts at 903 d: Co-57, Co-58", conc["Co-57"] * m.factor(Ts["Co-57"], 903 * D), ".4f",
         f"{conc['Co-58'] * m.factor(Ts['Co-58'], 903 * D):.6f}")
    lo = dict(conc, **{"Co-57": 1.0})
    r.kv("Co-57 ten times less", m.mix_time(lo, lim, Ts) / D, ".1f", "d")
    for a, b in (("Co-57", "Co-58"), ("Co-58", "Co-57")):
        q = {k: v for k, v in conc.items() if k != b}
        r.kv(f"Cu-64 with {a} only", m.mix_time(q, lim, Ts) / D, ".2f", "d")
    r.kv("all three", m.mix_time(conc, lim, Ts) / D, ".2f", f"d; Co-58 adds {(m.mix_time(conc, lim, Ts) - m.mix_time({k: v for k, v in conc.items() if k != 'Co-58'}, lim, Ts)) / H:.1f} h; over Cu-64 alone {m.mix_time(conc, lim, Ts) / m.time_to_level(Ts['Cu-64'], conc['Cu-64'], 1.0):.0f}")
    sl = {k: c.scenario_level(k) for k in conc}
    r.line("levels of the heap scenario: " + ", ".join(f"{k} {v:.3g}" for k, v in sl.items()))
    r.line("fractions at the start: " + ", ".join(f"{k} {conc[k] / sl[k]:.3g}" for k in conc))
    for k in conc:
        r.kv(f"  {k} alone", m.time_to_level(Ts[k], conc[k], sl[k]) / D, ".1f", "d")
    ts = m.mix_time(conc, sl, Ts)
    r.kv("  mixture", ts / D, ".1f", "d; then " + ", ".join(f"{k} {conc[k] / sl[k] * m.factor(Ts[k], ts):.2f}" for k in conc))
    r.kv("sum at 30 d", m.sum_of_fractions(conc, lim, Ts, 30 * D), ".2f")
    r.save(c.out("we6"))
    return V


if __name__ == "__main__":
    main()
