"""DS-III tasks 4-5: decay heat, coastdown, natural circulation, gamma heating.

Owner chapters (read by name):
  Ch 22 decay heat (ENDF/B-VIII.0 summation, D-914), the scram, the
        loss-of-flow teaching reference, natural circulation, the pool;
  Ch 23 gamma heating of targets, the Way-Wigner form, the capsule record.
New arithmetic: percentage bases of every method comparison (D-915), the
energy and rise checks, and the comparison of the loop-flow transient with
the benchmark's own LOF numbers as differences in kelvin (temperatures are
not compared in percent).

Writes expected/ds3_decay.txt.
"""
from __future__ import annotations

import contextlib
import functools
import io
import math

import numpy as np

from ds3_lib import (R, Report, handover, inside, load, pct_of, read_cols, read_kv,
                     read_row)

TIMES = ("1 s", "10 s", "1 min", "1 h", "1 d", "1 week")


# [start: bases]
def bases(sum_over_ww: float) -> tuple[float, float]:
    """One fact, two bases: Way-Wigner below the summation on the
    summation base, and the summation above Way-Wigner on the WW base."""
    ww_below = 100.0 * (1.0 / sum_over_ww - 1.0)      # WW/sum - 1
    sum_above = 100.0 * (sum_over_ww - 1.0)           # sum/WW - 1
    return ww_below, sum_above
# [end: bases]


@functools.lru_cache(maxsize=None)
def nc_wall(hour_p0: float) -> dict:
    """Hot-channel wall in steady natural circulation by the hand method of
    Chapter 22 (rise x factors + film drop x factors), once with the
    benchmark factors, once with the factors of our core. hour_p0 = decay
    power (W) that goes into the water."""
    c22 = load(22, "common")
    core = c22.Core()
    nc = core.nc_steady(hour_p0)
    q2 = hour_p0 * (1 - core.thermal()["fd"]) / core.area
    film = q2 / core.h_film(-nc["W"], nc["Tc"])
    h19, fe = handover(19), float(R("hrr.hcf_engineering"))
    frl, fz = (float(R("hrr.hcf_radial_local")), float(R("hrr.hcf_axial")))
    fw = h19["F_RL_water_rise_water_trap"] * fe
    ff = h19["F_RL_film_water_trap"] * h19["F_z_cosine"] * fe
    t0 = core.Tpool
    return dict(rise=nc["dT"], film=film, fw=fw, ff=ff,
                bench=t0 + frl * fe * nc["dT"] + frl * fz * fe * film,
                ours=t0 + fw * nc["dT"] + ff * film)


# [start: coupled]
@functools.lru_cache(maxsize=None)
def coupled(n: int = 40, dt: float = 0.05) -> dict:
    """The capsule when only the WATER stops taking heat: the wall stays in
    contact with the target through the gas gap and warms with it. Radial
    implicit finite volumes in the target (constant kappa, uniform source, as
    Chapter 23's radial model) and one node for the Al wall; the gap
    conductance is the steady one. Returns the time at which the target
    centre reaches the melting temperature, and the lumped hand estimate."""
    cap23, tr, src = (load(23, "capsule"), load(23, "l_transient"),
                      load(23, "l_source"))
    with inside(23), contextlib.redirect_stdout(io.StringIO()):
        s = src.sources()
        c = cap23.chain("TeO2", src=s)
        lp = tr.lumped_params(s, c)
    r_t, t_w = c["r_t"], 0.5 * (c["t_wi"] + c["t_wo"])
    kap = c["q1"] / (4 * math.pi * (c["t_c"] - c["t_s"]))
    edge = np.linspace(0.0, r_t, n + 1)
    rc = 0.5 * (edge[1:] + edge[:-1])
    vol = math.pi * (edge[1:] ** 2 - edge[:-1] ** 2)            # m3 per m
    m_cp = lp["m_t"] * lp["cp_t"] / lp["L"]                    # J/(m K)
    heat = np.append(c["q1"] * vol / vol.sum(), c["q1_w"])      # W/m
    cp = np.append(m_cp * vol / vol.sum(), lp["C"] / lp["L"] - m_cp)
    a = np.zeros((n + 1, n + 1))

    def link(i, j, g):
        a[i, i] += g
        a[j, j] += g
        a[i, j] -= g
        a[j, i] -= g

    for i in range(n - 1):
        link(i, i + 1, 2 * math.pi * kap / math.log(rc[i + 1] / rc[i]))
    gap = c["q1"] / (c["t_s"] - t_w)                           # W/(m K)
    link(n - 1, n, 1 / (math.log(r_t / rc[-1]) / (2 * math.pi * kap)
                        + 1 / gap))
    step = np.linalg.inv(np.diag(cp / dt) + a)
    top = c["q3"] * rc[0] ** 2 / (4 * kap)                     # centre
    t = np.append(c["t_s"] + c["q3"] * (r_t ** 2 - rc ** 2) / (4 * kap), t_w)
    melt = read_cols(23, "l_screening", "TeO2 He centre")[2]
    start = float((cp * t).sum() / cp.sum())
    now, prev = 0.0, t[0] + top
    while t[0] + top < melt:
        prev = t[0] + top
        t = step @ (cp / dt * t + heat)
        now += dt
    now -= dt * (t[0] + top - melt) / (t[0] + top - prev)
    rate = lp["P"] / lp["C"]
    return dict(t=float(now), wall=float(t[n]), rate=float(rate),
                start=start, hand=float((melt - start) / rate))
# [end: coupled]


def solve() -> dict:
    src = {t: [float(x) for x in read_row(22, "l_sources_c", t)[1:]]
           for t in TIMES}
    ww = {t: float(read_row(22, "l_waywigner_c", t)[3])
          for t in ("10 s", "100 s", "1 h", "1 d", "10 d")}
    ww23 = {t: read_cols(22, "l_ch23_a", str(t))
            for t in (10, 60, 600, 3600, 86400)}
    lof = {k: read_kv(22, "l_lofphases", k, f) for k, f in (
        ("trip (pump flow 0.85)", 0),
        ("first fuel maximum (before the scram bites)", 0),
        ("core flow passes zero", 0), ("second fuel maximum", 0),
        ("coolant-node maximum", 0), ("outlet maximum 2 Tc - Tin", 0),
        ("most negative core flow", 0))}
    lof["t_second"] = read_kv(22, "l_lofphases", "second fuel maximum", 1)
    bench = {tau: [float(x) for x in read_row(22, "we7_lof", tau)[1:]]
             for tau in ("1 s", "25 s")}
    nc = {t: [float(x) for x in read_row(22, "l_nccore_a", t)[1:]]
          for t in ("1 min", "10 min", "1 h", "1 d")}
    pool = {t: float(read_row(22, "l_pool_a", t)[1]) for t in
            ("1 min", "1 h", "1 d")}          # all decay heat, with U-239, Np-239
    pool1h = [float(x) for x in read_row(22, "l_pool_a", "1 h")[1:]]
    lof["t_first"] = read_kv(
        22, "l_lofphases", "first fuel maximum (before the scram bites)", 1)
    total = pool
    pool = dict(mass_t=read_kv(22, "l_pool_a", "  mass M = rho V"),
                mcp=read_kv(22, "l_pool_a", "  heat capacity M cp"))
    heat = {m: read_cols(23, "l_source_q", m)
            for m in ("TeO2", "MoO3", "Lu2O3", "Cu", "Al wall")}
    cap = dict(
        m=read_kv(23, "l_lumped", "target mass, cp (Dulong-Petit)", 0),
        cp=read_kv(23, "l_lumped", "target mass, cp (Dulong-Petit)", 1),
        m_al=read_kv(23, "l_lumped", "Al wall mass"),
        C=read_kv(23, "l_lumped", "heat capacity C"),
        P=read_kv(23, "l_lumped", "power P (target + wall)"),
        rate=read_kv(23, "l_lumped", "adiabatic rate q/c_p (target)"),
        tau=read_kv(23, "l_lumped", "time constant tau = C/UA"),
        mean=read_kv(23, "l_loss", "mean target temperature at the start"),
        centre=read_cols(23, "l_screening", "TeO2 He centre")[0],
        u=read_cols(23, "l_screening", "TeO2 He centre")[1],
        ar=read_cols(23, "l_screening", "TeO2 Ar centre")[0],
        u_ar=read_cols(23, "l_screening", "TeO2 Ar centre")[1],
        melt=read_cols(23, "l_screening", "TeO2 He centre")[2],
        lu=read_cols(23, "l_screening", "Lu2O3 He centre")[0],
        t_loss=read_kv(23, "l_loss",
                       "h = 0 at power: centre reaches 733 C at"),
        t_mean=read_kv(23, "l_loss",
                       "hand count from the mean: (733 - mean)/rate"),
        t_centre=read_kv(23, "l_loss",
                         "hand count from the centre: (733 - centre)/rate"))
    ub = float(load(23, "common").t23("uncertainty")["q_rel"])
    cap["t_hot"] = (cap["melt"] - cap["mean"]) / (1 + ub) / cap["rate"]
    cap["t_bulk"] = float(load(23, "common").t23("flow")["t_bulk_C"])
    cycle_d = load(22, "common").cycle()["fpd"]
    return dict(u_heat=ub, total=total, cycle_d=cycle_d, src=src, ww=ww, ww23=ww23, lof=lof, bench=bench, nc=nc,
                pool1h=pool1h, pool=pool, heat=heat, cap=cap)


def report(d: dict) -> Report:
    r = Report()
    r.line("DS-III tasks 4-5: decay heat, coastdown, natural circulation,")
    r.line("gamma heating of targets")
    r.line()
    r.line("(a) Decay power after the Ch 14 cycle (Ch 22 summation, 10 MW)")
    r.table(["after shutdown", "P/P0", "kW"],
            [[t] + d["src"][t] for t in TIMES], ["", ".5f", ".1f"])
    r.kv("hand check at 1 h: 0.01110 x 10 MW", 0.01110 * 1e4, ".1f", "kW")
    r.line()
    r.line("(b) Way-Wigner against the summation: percentage bases (D-915)")
    r.line("Ch 22 history 40.14 FPD; WW/sum read from Ch 22")
    rows = []
    for t, q in d["ww"].items():
        below, above = bases(1.0 / q)
        rows.append([t, q, below, above])
    r.table(["t", "WW/sum", "WW vs sum, base sum %", "sum vs WW, base WW %"],
            rows, ["", ".3f", "+.1f", "+.1f"])
    r.line("Ch 23 history 30 d (Ch 22 l_ch23_a): total power and its gamma")
    r.line("part, each with both bases")
    rows = []
    for t, c in d["ww23"].items():
        tot = bases(c[1] / c[0])
        gam = bases(c[6])
        rows.append([f"{t} s", c[1] / c[0], tot[0], tot[1], c[6], gam[0],
                     gam[1]])
    r.table(["t", "sum/WW", "WW<sum %", "sum>WW %", "g sum/WW",
             "WW<sum %", "sum>WW %"],
            rows, ["", ".3f", "+.1f", "+.1f", ".3f", "+.1f", "+.1f"])
    r.line("columns 3-4: total delayed power; 6-7: delayed gamma part")
    s30, s40 = d["ww23"][3600][1], d["src"]["1 h"][0]
    r.kv("sum at 1 h: 30 d history", s30, ".5f")
    r.kv("sum at 1 h: 40.14 d history", s40, ".5f")
    r.kv("30 d below 40.14 d, base 40.14 d", pct_of(s30, s40), "+.2f", "%")
    r.line()
    r.line("(c) First minutes after a scram (Ch 22, -10 dollars)")
    r.kv("fission power falls below decay at", read_kv(
        22, "l_scram", "fission power falls below decay at"), ".2f", "s")
    e_f = read_kv(22, "l_scram", "fission energy after the scram (600 s)")
    e_d = read_kv(22, "l_scram", "decay energy in the same 600 s")
    r.kv("fission energy in 600 s", e_f, ".2f", "MJ")
    r.kv("decay energy in 600 s", e_d, ".2f", "MJ")
    r.kv("decay share of the first 600 s", 100 * e_d / (e_f + e_d), ".1f",
         "%")
    r.line()
    r.line("(d) Loss-of-flow teaching reference (Ch 22; not a limit)")
    r.kv("initial power of THIS transient (not 10 MW)", read_kv(
        22, "l_lofmodel", "initial total power (benchmark)"), ".1f", "MW")
    lf = d["lof"]
    r.kv("trip at pump flow fraction 0.85", lf["trip (pump flow 0.85)"],
         ".3f", "s")
    r.kv("first fuel maximum", lf["first fuel maximum (before the scram "
                                    "bites)"], ".2f", "C")
    r.kv("  at", read_kv(22, "l_lofphases", "first fuel maximum (before "
                         "the scram bites)", 1), ".2f", "s")
    r.kv("core flow passes zero", lf["core flow passes zero"], ".1f", "s")
    r.kv("second fuel maximum", lf["second fuel maximum"], ".2f", "C")
    r.kv("  at", lf["t_second"], ".1f", "s")
    r.kv("outlet maximum 2 Tc - Tin", lf["outlet maximum 2 Tc - Tin"],
         ".2f", "C")
    r.kv("most negative core flow", lf["most negative core flow"], ".3f",
         "kg/s")
    r.kv("second maximum above first, K", lf["second fuel maximum"]
         - lf["first fuel maximum (before the scram bites)"], ".2f", "K")
    fb = read_kv(22, "l_lowflow_a", "friction loss of the 551-channel bundle")
    fc = read_kv(22, "l_lowflow_a", "  Ch 20 channel friction loss")
    r.kv("friction loss, 551-channel bundle (Ch 22)", fb, ".2f", "kPa")
    r.kv("friction loss, inner channel (Ch 20)", fc, ".2f", "kPa")
    r.kv("bundle above inner channel, base inner", pct_of(fb, fc), "+.1f",
         "%")
    r.line("Benchmark LOF at 12 MW (Ch 22 we7_lof) against ANL, in kelvin")
    rows = []
    for tau, v in d["bench"].items():
        rows.append([tau, v[1], v[2], v[1] - v[2], v[3], v[4], v[3] - v[4]])
    r.table(["tau", "fuel C", "ANL", "diff K", "outlet C", "ANL", "diff K"],
            rows, ["", ".1f", ".1f", "+.1f", ".1f", ".1f", "+.1f"])
    r.line()
    r.line("(e) Natural circulation after the cycle (Ch 22 core model)")
    rows = []
    for t, v in d["nc"].items():
        rows.append([t, v[0], v[1], v[3], v[5]])
    r.table(["after shutdown", "P kW", "W kg/s", "rise K", "Tw hot C"],
            rows, ["", ".1f", ".3f", ".2f", ".1f"])
    p1, w1 = d["nc"]["1 h"][0], d["nc"]["1 h"][1]
    r.kv("hand check 1 h: P/(W cp)", p1 * 1e3 / (w1 * 4179.0), ".2f", "K")
    r.kv("pool heat-up rate at 1 h (adiabatic)", d["pool1h"][1], ".3f",
         "K/h")
    r.kv("pool decay power at 1 h (Ch 22 l_pool)", d["pool1h"][0], ".1f",
         "kW")
    r.kv("pool water heat capacity M cp", read_kv(
        22, "l_pool_a", "  heat capacity M cp"), ".1f", "MJ/K")
    act = [float(x) for x in read_row(22, "l_actinides", "1 h")[1:3]]
    r.kv("U-239 + Np-239 share of P0 at 1 h", sum(act), ".5f")
    r.kv("  as power at 10 MW", sum(act) * 1e4, ".1f", "kW")
    r.kv("pool power minus core fission-product power", d["pool1h"][0]
         - d["src"]["1 h"][1], ".1f", "kW")
    r.line()
    r.line("(f) Gamma heating of targets, trap centre midplane (Ch 23)")
    rows = []
    for m in ("TeO2", "MoO3", "Lu2O3", "Cu"):
        g, n, loc, tot = read_cols(23, "l_source_q", m)
        rows.append([m, g, n, loc, tot])
    r.table(["target", "gamma W/g", "neutron", "local", "total W/g"],
            rows, ["", ".3f", ".4f", ".4f", ".3f"])
    r.kv("water: trap / core centre", read_kv(
        23, "l_trap", "water: trap / core centre"), ".4f")
    r.kv("photon share of deposited energy", read_kv(
        23, "l_capture_budget", "core photon share of deposited energy"),
        ".4f")
    r.kv("TeO2 capsule: target centre, He fill", read_kv(
        23, "we1_centre", "target centre"), ".2f", "C")
    r.kv("TeO2 capsule: u_T of the centre", read_cols(
        23, "l_screening", "TeO2 He centre")[1], ".2f", "K")
    r.kv("target mass", read_kv(
        23, "l_lumped", "target mass, cp (Dulong-Petit)", 0), ".1f", "g")
    r.kv("target c_p (Dulong-Petit)", read_kv(
        23, "l_lumped", "target mass, cp (Dulong-Petit)", 1), ".3f",
        "J/(g K)")
    r.kv("Al wall mass", read_kv(23, "l_lumped", "Al wall mass"), ".2f", "g")
    r.kv("heat capacity C of target + wall", read_kv(
        23, "l_lumped", "heat capacity C"), ".2f", "J/K")
    r.kv("power P of target + wall", read_kv(
        23, "l_lumped", "power P (target + wall)"), ".2f", "W")
    r.kv("adiabatic rate q/c_p", read_kv(
        23, "l_lumped", "adiabatic rate q/c_p (target)"), ".3f", "K/s")
    sc = read_cols(23, "l_screening", "TeO2 He centre")
    r.kv("property temperature used for screening (Ch 23)", sc[2], ".1f",
         "C")
    r.kv("  its distance from the computed centre", sc[3], ".1f", "K")
    r.kv("  screening indicator z = distance / u_T", sc[4], ".1f")
    r.kv("Lu2O3 target centre, He fill", read_cols(
        23, "l_screening", "Lu2O3 He centre")[0], ".1f", "C")
    r.kv("capsule time constant", read_kv(
        23, "l_lumped", "time constant tau = C/UA"), ".2f", "s")
    r.kv("no cooling: centre reaches 733 C at", read_kv(
        23, "l_loss", "h = 0 at power: centre reaches 733 C at"), ".1f",
        "s")
    c = d["cap"]
    r.kv("  hand: (733 - mean)/rate, mean " + format(c["mean"], ".1f") + " C",
         (c["melt"] - c["mean"]) / c["rate"], ".1f", "s")
    r.kv("  wrong start: (733 - centre)/rate", (c["melt"] - c["centre"])
         / c["rate"], ".1f", "s")
    r.kv("hand: 20.0 g x 3.698 + 4.76 g x 2.919", c["m"] * d["heat"]["TeO2"][3]
         + c["m_al"] * d["heat"]["Al wall"][3], ".2f", "W")
    k = coupled()
    r.kv("only the water gone, wall in contact: centre at 733 C after",
         k["t"], ".1f", "s")
    r.kv("  hand: (733 - capacity-weighted mean)/(P/C)", k["hand"], ".1f",
         "s")
    r.kv("  that mean at the start", k["start"], ".1f", "C")
    r.kv("  P/C", k["rate"], ".2f", "K/s")
    r.kv("  the wall at that moment", k["wall"], ".0f", "C")
    r.kv("target alone, heating 25 % higher, same start", c["t_hot"], ".1f",
         "s")
    r.kv("rise of the centre above the water", c["centre"] - c["t_bulk"],
         ".1f", "K")
    r.kv("  its uncertainty, base that rise", 100 * c["u"]
         / (c["centre"] - c["t_bulk"]), ".0f", "%")
    r.line()
    r.line("(g) All decay heat, and the wall of our hot channel (Ch 22 method)")
    r.table(["after shutdown", "fission products kW", "all kW"],
            [[t, d["src"][t][1], d["total"][t]] for t in
             ("1 min", "1 h", "1 d")], ["", ".1f", ".1f"])
    w = nc_wall(d["src"]["1 h"][1] * 1e3)
    r.kv("1 h: rise of the mean channel", w["rise"], ".2f", "K")
    r.kv("1 h: film drop of the mean channel", w["film"], ".2f", "K")
    r.kv("factors of our core: water, film", w["fw"], ".2f")
    r.kv("  (film)", w["ff"], ".2f")
    r.kv("1 h: hot wall, benchmark factors", w["bench"], ".1f", "C")
    r.kv("1 h: hot wall, our core", w["ours"], ".1f", "C")
    r.kv("Way-Wigner history (Ch 14 teaching cycle)", d["cycle_d"], ".2f",
         "d")
    r.kv("pool: rate at 1 h from M cp", d["pool1h"][0] * 3.6
         / d["pool"]["mcp"], ".3f", "K/h")
    return r


def main():
    report(solve()).save("companion/ch24/expected/ds3_decay.txt")


if __name__ == "__main__":
    main()
