"""DS-VIII task 3: the pool wall as two limiting walls, and the slow wave."""
from __future__ import annotations

import ds8_lib as L


def share_equal(a: float) -> float:
    """Restraint share r (assumed linear mixture, r = 0 cantilever, r = 1 no bending) at which
    heat and earthquake, both counted from zero, change the stress equally:
    r heat = (1 - r) slope a."""
    q = L.wall_slope() * a
    return q / (q + L.wall_inputs()["heat"])


def mixture(a: float, r: float, sign: int) -> float:
    return (1 - r) * L.wall(a)["total"] + sign * r * L.wall_inputs()["heat"]


def limits() -> dict:
    """Ground acceleration (g) at which the wet face of the cantilever reaches f_ct."""
    w, s = L.wall_inputs(), L.wall_slope()
    k, own = L.sa_over_pga(1 / L.wall_frequency(), 0.05), L.wall(1.0)["self"]
    return dict(base=(w["fct"] - w["water"]) / s, weight=(w["fct"] - w["water"] + own) / s,
                flexible=(w["fct"] - w["water"]) / s / k)


def variations(a: float) -> dict:
    """Wet face of the cantilever, one thing changed at a time (MPa)."""
    w, base = L.wall_inputs(), L.wall(a)
    f = L.wall_frequency()
    k = L.sa_over_pga(1 / f, 0.05)
    q = base["push"] + base["own"]
    fw = L.wall_frequency_water()
    kw = L.sa_over_pga(1 / fw, 0.05)
    tall = 7.5 / w["h"]                                    # wall up to the freeboard line
    return dict(base=base["total"], no_own=base["total"] - base["own"], weight=base["total"] - base["self"],
                vertical=base["total"] + L.KV * a * w["water"], flexible=w["water"] + k * q, f=f, k=k,
                fw=fw, kw=kw, flexible_water=w["water"] + kw * q, tall=base["total"] + (tall ** 2 - 1) * base["own"])


def main():
    rep = L.Report()
    w = L.wall_inputs()
    rep.line("DS-VIII task 3: wet face at the foot of the pool wall (MPa, tension +)")
    rep.line("r*: heat = earthquake, both from zero")
    rep.kv("still water, cantilever", w["water"], ".3f", "MPa")
    rep.kv("temperature, wall that cannot bend", w["heat"], ".3f", "MPa (sign: which face)")
    rep.kv("earthquake, cantilever, per g", L.wall_slope(), ".3f", "MPa/g")
    lim = limits()
    rep.kv("ground acceleration at f_ct", lim["base"], ".3f", "g")
    rep.kv("same with the weight of the wall", lim["weight"], ".3f", "g")
    rep.kv("same if the wall is not rigid", lim["flexible"], ".3f", "g")
    rep.kv("return period of the first", 1 / L.rate(lim["base"]), ".0f", "a")
    rep.line()
    rep.line("class    a g   F water kN/m   M water   M own   push   own   total  r*")
    for n, c in L.classes().items():
        x = L.wall(c["a"])
        rep.line(f"{n} {c['a']:7.3f} {x['F']:11.1f} {x['M']:10.1f} {x['Mown']:8.1f} {x['push']:6.3f} {x['own']:6.3f} {x['total']:6.3f} {share_equal(c['a']):6.3f}")
    rep.line()
    v = variations(L.classes()["SC-D"]["a"])
    rep.line("SC-D, one thing changed at a time")
    rep.kv("as above", v["base"], ".3f", "MPa")
    rep.kv("without the wall's own mass", v["no_own"], ".3f", "MPa")
    rep.kv("with the self weight of the wall", v["weight"], ".3f", "MPa")
    rep.kv("water heavier by 0.5 a_d", v["vertical"], ".3f", "MPa")
    rep.kv("first frequency, uncracked, no water", v["f"], ".1f", "Hz")
    rep.kv("record there over PGA, 5 percent", v["k"], ".3f")
    rep.kv("seismic part times that ratio", v["flexible"], ".3f", "MPa")
    rep.kv("first frequency with the water", v["fw"], ".1f", "Hz")
    rep.kv("record there; stress", f"{v['kw']:.3f}; {v['flexible_water']:.3f}", "", "MPa")
    rep.kv("wall 7.5 m high instead of 7 m", v["tall"], ".3f", "MPa")
    rep.line()
    rep.line("middle wall, r = 0.3: total at the wet face, water colder / warmer")
    rep.line(f"no earthquake {mixture(0, 0.3, 1):6.3f} {mixture(0, 0.3, -1):6.3f}")
    for n, c in L.classes().items():
        rep.line(f"{n}          {mixture(c['a'], 0.3, 1):6.3f} {mixture(c['a'], 0.3, -1):6.3f}")
    rep.line()
    rep.line("slow wave: rise of the water at the wall (m)")
    rep.line("class   record at 3.62 s   PGA used by mistake")
    for n, c in L.classes().items():
        s = L.slosh(c["a"])
        rep.line(f"{n} {s['eta']:14.3f} {s['wrong']:18.2f}")
    rep.kv("Chapter 46 with its assumed 0.1 g", L.slosh(1.0)["ch46"], ".3f", "m")
    rep.line()
    m, f = L.wave_share()
    rep.kv("mass of the wave / mass moving with the wall", m, ".2f")
    rep.kv("force with the wave / without it", f, ".3f")
    rep.line()
    rep.line("60 records at the period of the wave, by their lowest frequency")
    for f in (L.R("st.ground_motion")["f_lo_Hz"], 0.1):
        rep.line(f"  {f:.1f} Hz   mean, least, most   " + "  ".join(f"{x:.3f}" for x in L.slow_ratio(f)))
    L.save("ds8_pool", rep)


if __name__ == "__main__":
    main()
