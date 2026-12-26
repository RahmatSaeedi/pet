"""Chapter 20, lesson groups h, i, j and WE 20-5 ... 20-7: plate frequency
and flow excitation, Monte Carlo of the hot-channel velocity, pressure along
the channel, pump and system curves.

    python companion/ch20/lessons_hij.py
"""
from __future__ import annotations

import math
import random

import common as c
from common import model as m
from homayoun.report import Report, write_csv
import we4_gap

OUT = "companion/ch20/expected/"
AL = c.reg("hyd20.al6061")
E, NU, RHO_AL = AL["E_GPa"] * 1e9, AL["nu"], AL["rho"]
RHO_MEAT = float(c.reg("hrr_safety13.meat_density_leu")) * 1e3


def fiv():
    """Frequencies of the HRR plate in air and in water (A-387): first
    clamped shape across the width, n half-waves along the 62.5 cm plate,
    water closed in by the side plates and at zero extra pressure at the two
    ends of the channel."""
    base = c.core()
    w = base["w"]
    rho = w["rho"]
    v = base["std"].channels[0].velocity(base["dpc_std"], rho, w["mu"])
    fv = c.ch20("fiv")
    # [start: freq]
    d = m.flexural_rigidity(E, c.T_PLATE, NU)
    m_pl = RHO_MEAT * c.T_MEAT + RHO_AL * 2 * c.T_CLAD     # kg/m2
    f_dry = m.plate_frequency(d, m_pl, c.WIDTH)
    f_shed = m.shedding_frequency(fv["strouhal"], v, c.T_PLATE)
    # [end: freq]
    phi = m.shape_numbers()
    r = Report()
    r.line("Lesson h-oscillator / WE 20-7: HRR plate frequencies and excitation")
    r.kv("D (N m), plate mass (kg/m2)", f"{d:.4f}  {m_pl:.4f}")
    r.kv("beam roots 1, 2", f"{m.beam_root(1):.6f}  {m.beam_root(2):.6f}")
    r.kv("first frequency in air (Hz)", f_dry, ".1f")
    r.kv("second frequency in air (Hz)", m.plate_frequency(d, m_pl, c.WIDTH, 2), ".1f")
    d_sw = E * (c.T_PLATE ** 3 - c.T_MEAT ** 3) / (12 * (1 - NU ** 2))
    r.kv("first frequency in air, sandwich D (Hz)", m.plate_frequency(d_sw, m_pl, c.WIDTH), ".1f")
    r.kv("shape: mean phi (mean phi^2 = 1), squared", f"{phi[0]:.4f}  {phi[0]**2:.4f}")
    r.line()
    r.line("Added mass of one channel, half-wave along the plate (kg/m2)")
    for half in (0.625, 0.20, 0.10, 0.08):
        ma = m.added_mass_long(rho, half, c.GAP)
        r.kv(f"  {half*100:4.1f} cm: formula, /plate mass, with cross-flow",
             f"{ma:.0f}  {ma/m_pl:.1f}  {m.added_mass_slot(rho, half, c.GAP, c.WIDTH):.0f}")
    ma1 = m.added_mass_long(rho, c.L_CH, c.GAP)
    r.kv("longest wave by hand, f_air / sqrt(1 + m_a/m) (Hz)",
         f_dry / math.sqrt(1 + ma1 / m_pl), ".1f")
    r.line()
    r.line("Series of frequencies (Hz), n half-waves over 62.5 cm")
    rows, series = [], {1: [], 2: [], 4: []}
    for n in range(1, 21):
        row = [n] + [m.wet_frequency(d, m_pl, c.WIDTH, c.L_CH, c.GAP, rho, n, k)
                     for k in (0, 1, 2, 4)]
        for k, x in zip((1, 2, 4), row[2:]):
            series[k].append(x)
        if n in (1, 2, 3, 5, 10, 12, 13, 15):
            rows.append(row)
    r.table(["n", "air", "one channel", "both", "opposite"], rows,
            ["d", ".0f", ".1f", ".1f", ".1f"])
    for k, name in ((1, "one"), (2, "both"), (4, "opposite")):
        write_csv(f"diagrams/data/ch20-freqs-{name}.csv", ["f", "y"],
                  [[x, 1.0] for x in series[k] if x < 700])
    r.kv("channel velocity (m/s)", v, ".4f")
    r.kv("shedding St v/a (Hz), St", f"{f_shed:.1f}  {fv['strouhal']:.2f}")
    below = [max(x for x in series[k] if x < f_shed) for k in (1, 2, 4)]
    above = [min(x for x in series[k] if x > f_shed) for k in (1, 2, 4)]
    r.kv("nearest lines below, one / both / opposite (Hz)", "  ".join(f"{x:.0f}" for x in below))
    r.kv("nearest lines above, one / both / opposite (Hz)", "  ".join(f"{x:.0f}" for x in above))
    zeta = fv["damping"]
    r.kv("peak amplification 1/(2 zeta), zeta", f"{1/(2*zeta):.1f}  {zeta:.2f}")
    q_rms = fv["buffet_rms"] * m.dyn(rho, v)
    r.kv("illustrative 5 % rms of rho v^2/2 (Pa)", q_rms, ".1f")
    r.kv("its static w_max (um)", m.clamped_wmax(q_rms, c.WIDTH, d) * 1e6, ".4f")
    ho = c.reg("hyd20.ho2004")
    b_ho = ho["channel_width_mm"] * 1e-3
    m_ho = RHO_AL * ho["plate_mm"][2] * 1e-3
    d_ho = m.flexural_rigidity(ho["E_GPa"] * 1e9, ho["plate_mm"][2] * 1e-3, NU)
    r.line()
    r.kv("Ho 2004: model f in air (Hz), measured",
         f"{m.plate_frequency(d_ho, m_ho, b_ho):.0f}  {ho['f_air_Hz']:.0f}")
    r.kv("Ho 2004: measured (f_air/f_water)^2", (ho["f_air_Hz"] / ho["f_water_Hz"]) ** 2, ".1f")
    r.save(OUT + "we7_fiv.txt")
    rows = [[x / 50.0, m.oscillator_gain(x / 50.0, zeta)] for x in range(0, 151)]
    write_csv("diagrams/data/ch20-resonance.csv", ["r", "a"], rows)


def mc():
    """WE 20-6: Monte Carlo of the channel-average gap of one inner channel
    (normal, sd from A-386) -> velocity ratio and coolant-rise factor."""
    tol = c.ch20("tolerance")
    base = c.core()
    rng = random.Random(tol["seed"])
    n = int(tol["n_mc"])
    sd = tol["gap_sd_mm"] * c.MM
    w = base["w"]
    nom = base["std"].channels[0]
    v0 = nom.velocity(base["dpc_std"], w["rho"], w["mu"])
    # response curve on a grid (the element flow change of one channel is
    # 0.2 % per 0.1 mm, neglected here) then sampling
    grid = [c.GAP + (k - 40) * 0.01e-3 for k in range(81)]
    vg = []
    for g in grid:
        ch = m.Channel("h", c.WIDTH, g, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
        vg.append(ch.velocity(base["dpc_std"], w["rho"], w["mu"]) / v0)
    ratios, rises = [], []
    for _ in range(n):
        g = rng.gauss(c.GAP, sd)
        vr = m.interp(g, grid, vg)
        ratios.append(vr)
        rises.append(1.0 / (vr * g / c.GAP))
    ratios.sort()
    rises.sort()
    mean = sum(ratios) / n
    sdv = (sum((x - mean) ** 2 for x in ratios) / (n - 1)) ** 0.5
    k = (vg[41] - vg[39]) / (grid[41] - grid[39]) * c.GAP   # d(v/v0)/d(g/g0)
    r = Report()
    r.line("WE 20-6: Monte Carlo of the hot-channel gap (synthetic tolerance)")
    r.kv("samples, seed", f"{n}  {tol['seed']}")
    r.kv("gap sd (mm), relative", f"{sd*1e3:.3f}  {sd/c.GAP:.4f}")
    r.kv("sensitivity d ln v / d ln g", k, ".4f")
    r.kv("linear sd of v/v0", k * sd / c.GAP, ".5f")
    r.kv("MC mean, sd of v/v0", f"{mean:.5f}  {sdv:.5f}")
    r.kv("MC 5th percentile of v/v0", ratios[int(0.05 * n)], ".4f")
    r.kv("MC 95th pct of rise factor", rises[int(0.95 * n)], ".4f")
    r.kv("linear 95 % rise: 1 + 1.645 (1+k) sd/g", 1 + 1.645 * (1 + k) * sd / c.GAP, ".4f")
    r.kv("MC 99.9th pct of rise factor", rises[int(0.999 * n)], ".4f")
    r.save(OUT + "we6_mc.txt")


def pressure():
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    v = base["std"].channels[0].velocity(base["dpc_std"], rho, mu)
    v_box = base["q_std"] / c.BOX_AREA
    p_in = c.P_IN_BAR * 1e5
    zs = [k * c.L_CH / 25 for k in range(26)]
    p = c.pressure_profile(v, w, base["sig_std"], v_box, p_in, zs)
    n97 = c.reg("ch21_water.if97_region4_n")      # saturation line, IF97
    slope = (m.t_sat_if97(1.75, n97) - m.t_sat_if97(1.65, n97)) / 0.1     # K/bar
    dh = c.model.slot_dh(c.WIDTH, c.GAP)
    f = c.model.f_channel(c.model.reynolds(rho, v, dh, mu), c.GAP / c.WIDTH)
    r = Report()
    r.line("Lesson j-pressure: static pressure along the inner channel (down)")
    r.kv("pressure in the upper box (bar)", c.P_IN_BAR, ".3f")
    r.kv("v box, v channel (m/s)", f"{v_box:.4f}  {v:.4f}")
    r.kv("friction gradient f dyn/D_h (Pa/m)", f * m.dyn(rho, v) / dh, ".1f")
    r.kv("gravity gradient rho g (Pa/m)", rho * m.G, ".1f")
    r.kv("net gradient (Pa/m)", f * m.dyn(rho, v) / dh - rho * m.G, ".1f")
    for z, pp in ((zs[0], p[0]), (zs[12], p[12]), (zs[-1], p[-1])):
        ts = m.t_sat_if97(pp / 1e5, n97)
        r.kv(f"  z = {z*1e3:5.1f} mm: p (bar), T_sat (C)", f"{pp/1e5:.4f}  {ts:.2f}")
    r.kv("dT_sat/dp near 1.7 bar (K/bar)", slope, ".3f")
    r.save(OUT + "l_pressure.txt")
    write_csv("diagrams/data/ch20-pressure.csv", ["z", "p"],
              [[z * 1e3, pp / 1e5] for z, pp in zip(zs, p)])


def pump():
    """WE 20-5: operating point with a teaching pump and loop (A-388); then
    the same pump with one standard element 50 % blocked at its inlet."""
    pu = c.ch20("pump")
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    q0 = base["q_tot"]
    dp_core = base["dp"]
    dp_loop = dp_core * pu["loop_share"] / (1 - pu["loop_share"])
    r_loop = dp_loop / q0 ** 2
    dp_tot = dp_core + dp_loop
    h0 = dp_tot / (1 - pu["shape_a"])
    r = Report()
    r.line("WE 20-5: pump curve, system curve and the operating point")
    r.kv("core loss at Q0 (kPa)", dp_core / 1e3, ".3f")
    r.kv("rest of loop at Q0 (kPa)", dp_loop / 1e3, ".3f")
    r.kv("pump shut-off rise H0 (kPa)", h0 / 1e3, ".3f")
    # system with the core network: solve Q such that H(Q) = loop + core(Q)

    def core_dp(q, paths):
        return m.solve_network(paths, q, rho, mu)[0]

    def operate(paths):
        lo, hi = 0.5 * q0, 1.2 * q0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if m.pump_head(mid, h0, q0, pu["shape_a"]) > r_loop * mid ** 2 + core_dp(mid, paths):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    q_op = operate(base["paths"])
    r.kv("operating flow, nominal core (m3/h)", q_op * 3600, ".2f")
    # blocked element: one standard element with an extra K at its fitting
    blk = m.Path("blocked", base["std"].channels, a_fit=base["a_noz"],
                 k_fit=base["k_fit"] + 1 / 0.5 ** 2 - 1, n=1)
    std20 = m.Path("std", base["std"].channels, a_fit=base["a_noz"],
                   k_fit=base["k_fit"], n=c.N_STD - 1)
    paths_b = [std20, blk] + base["paths"][1:]
    q_b = operate(paths_b)
    dp_b, fl_b, _ = m.solve_network(paths_b, q_b, rho, mu)
    q_blk = fl_b[1]
    q_std_b = fl_b[0] / (c.N_STD - 1)
    r.kv("added K of a 50 % inlet blockage", 1 / 0.5 ** 2 - 1, ".1f")
    r.kv("operating flow with it (m3/h)", q_b * 3600, ".2f")
    r.kv("blocked element flow (m3/h)", q_blk * 3600, ".3f")
    r.kv("other standard elements (m3/h)", q_std_b * 3600, ".3f")
    r.kv("blocked / nominal element flow", q_blk / base["q_std"], ".4f")
    r.kv("core dp with blockage (kPa)", dp_b / 1e3, ".3f")
    r.save(OUT + "we5_pump.txt")
    rows = []
    for k in range(0, 41):
        q = q0 * (0.3 + 0.025 * k)
        rows.append([q * 3600, m.pump_head(q, h0, q0, pu["shape_a"]) / 1e3,
                     (r_loop * q ** 2 + core_dp(q, base["paths"])) / 1e3])
    write_csv("diagrams/data/ch20-pump.csv", ["q", "pump", "sys"], rows)


if __name__ == "__main__":
    fiv()
    mc()
    pressure()
    pump()
