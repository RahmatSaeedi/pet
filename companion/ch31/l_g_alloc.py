"""Lessons g-model and g-dual: allocating irradiation capacity among users.

Chapter 26 owns the capacity of the trap (capacity.* and demand.* keys, read
by name); this program only ADDS the allocation problem on top:

  1. how much of the trap the medical isotopes use (a read, not a model)
  2. what the reflector (graphite-row) positions can deliver to the three
     non-isotope users: NTD ingots, long NAA batches, beam tubes
  3. the linear programme that shares the positions, its dual (shadow
     prices), the integer answer, and an independent vertex enumeration.

Output: expected/l_g_alloc.txt
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.optimize import linprog

import common as c
from common import Report, data, m
import l_d_doping as d


# [start: capacity]
def ntd_batch_hours(rho_ohm_cm, pos, s):
    """Hours of one ingot irradiation to reach rho (thermal-equivalent fluence)."""
    n = d.needed_n(rho_ohm_cm, s["r"]["mobility_cm2_per_Vs"], s["e"])
    e = 1 + s["q0"] / pos["f"]
    return d.thermal_fluence(n, s["n30"], s["s0"], e) / pos["phi_th"] / 3600.0


def per_position_cycle(a, s, pos):
    """Output of ONE position over ONE cycle: NTD kg and NAA batches."""
    hrs = a["cycle_fpd"] * 24.0
    t_ntd = ntd_batch_hours(a["ntd_mean_rho_ohm_cm"], pos, s) + a["ntd_turn_h"]
    t_naa = a["naa_batch_h"] + a["ntd_turn_h"]
    return {"t_ntd_h": t_ntd, "ingots": hrs / t_ntd, "kg": hrs / t_ntd * a["ingot_mass_kg"],
            "t_naa_h": t_naa, "batches": hrs / t_naa}
# [end: capacity]


def build(a, s, pos, v_beam=None):
    y = per_position_cycle(a, s, pos)
    cyc = a["cycles_per_year"]
    dem_n = a["ntd_demand_t_per_year"] * 1000.0 / cyc            # kg per cycle
    dem_a = a["naa_demand_batches_per_year"] / cyc               # batches per cycle
    vb = a["value_beam_per_position_cycle"] if v_beam is None else v_beam
    val = {"NTD": y["kg"] * a["value_ntd_per_kg"],
           "NAA": y["batches"] * a["value_naa_per_batch"], "beam": vb}
    cap = {"NTD": dem_n / y["kg"], "NAA": dem_a / y["batches"], "beam": float(c.reg("beam")["max_tubes"])}
    p_avail = 8.0 - a["reserve_positions"]
    return y, val, cap, p_avail, dem_n, dem_a


def solve_lp(val, cap, p_avail, fixed_beam=None):
    c_ = -np.array([val["NTD"], val["NAA"], val["beam"]])
    bounds = [(0, cap["NTD"]), (0, cap["NAA"]),
              (0, cap["beam"]) if fixed_beam is None else (fixed_beam, fixed_beam)]
    res = linprog(c_, A_ub=[[1, 1, 1]], b_ub=[p_avail], bounds=bounds, method="highs")
    return res


def main():
    a = c.reg("allocation")
    s = d.silicon()
    pos = c.position("graphite_row")
    rep = Report()
    rep.line("1. Medical isotopes in the trap: read from Chapter 26")
    rows, tot = [], 0.0
    for iso in ("Lu-177", "I-131", "Cu-64"):
        t = c.trap_row(iso)
        rows.append([iso, t["cap"], t["dem"], t["share"] * 100])
        tot += t["share"]
    rep.table(["isotope", "capacity GBq/cyc", "demand GBq/cyc", "share of trap %"],
              rows, ["s", ".4g", ".4g", ".3f"])
    rep.kv("sum of shares (Ch 5 demand basis), percent", tot * 100, ".3f")
    rep.kv("trap share left for others, percent", (1 - tot) * 100, ".3f")
    rep.line()
    y, val, cap, p_av, dem_n, dem_a = build(a, s, pos)
    rep.line("2. What one graphite-row position gives in one cycle (phi_th "
             f"{pos['phi_th']:.2e}, f {pos['f']:g})")
    rep.kv("NTD irradiation time per ingot at rho = %g ohm cm (h)" % a["ntd_mean_rho_ohm_cm"],
           y["t_ntd_h"] - a["ntd_turn_h"], ".3f")
    rep.kv("cycle time per ingot incl. turnaround (h)", y["t_ntd_h"], ".3f")
    rep.kv("ingots per position-cycle", y["ingots"], ".2f")
    rep.kv("NTD silicon per position-cycle (kg)", y["kg"], ".1f")
    rep.kv("NAA batches per position-cycle", y["batches"], ".2f")
    rep.kv("NTD demand per cycle (kg)", dem_n, ".1f")
    rep.kv("NAA demand per cycle (batches)", dem_a, ".2f")
    rep.kv("positions needed for NTD demand", cap["NTD"], ".4f")
    rep.kv("positions needed for NAA demand", cap["NAA"], ".4f")
    rep.kv("positions available (8 - reserve)", p_av, ".1f")
    rep.line()
    rep.table(["user", "value per position-cycle", "cap (positions)"],
              [[k, val[k], cap[k]] for k in ("NTD", "NAA", "beam")], ["s", ".1f", ".4f"])
    rep.line()
    rep.line("3. The linear programme: maximise value, sum x <= available")
    res = solve_lp(val, cap, p_av)
    xn, xa, xb = res.x
    rep.kv("LP optimum value", -res.fun, ".1f")
    rep.table(["user", "positions"], [["NTD", xn], ["NAA", xa], ["beam", xb]],
              ["s", ".4f"])
    lam_pos = -res.ineqlin.marginals[0]
    rep.kv("shadow price of one position-cycle", lam_pos, ".2f")
    rep.kv("reduced cost: NTD cap, NAA cap (value per extra position)",
           val["NTD"] - lam_pos, ".2f")
    rep.kv("  NAA cap", val["NAA"] - lam_pos, ".2f")
    # integer beam count 0,1,2
    rep.line()
    best = None
    rows = []
    for nb in (0, 1, 2):
        r = solve_lp(val, cap, p_av, fixed_beam=nb)
        v = -r.fun
        rows.append([nb, r.x[0], r.x[1], v])
        if best is None or v > best[3]:
            best = [nb, r.x[0], r.x[1], v]
    rep.table(["beam tubes", "NTD pos", "NAA pos", "value"], rows,
              ["d", ".4f", ".4f", ".1f"])
    rep.kv("best integer number of beam tubes", best[0], "d")
    rep.kv("relaxation gap (LP - integer)/LP", (-res.fun - best[3]) / -res.fun, ".5f")
    # independent: vertex enumeration with the beam count fixed at best[0]
    nb = best[0]
    cc = [val["NTD"], val["NAA"]]
    rows_ub = [[1, 1], [1, 0], [0, 1]]
    b_ub = [p_av - nb, cap["NTD"], cap["NAA"]]
    v2, arg = m.vertices_2d(cc, rows_ub, b_ub)
    rep.kv("vertex enumeration value + beam value", v2 + nb * val["beam"], ".1f")
    rep.kv("vertex enumeration NTD, NAA", arg[0], ".4f")
    rep.kv("  NAA", arg[1], ".4f")
    # break-even beam weight of each tube: value given up by NTD and NAA
    rep.line()
    vx = []
    for nb2 in (0, 1, 2):
        r = solve_lp(val, cap, p_av, fixed_beam=nb2)
        vx.append(-r.fun - nb2 * val["beam"])
    rep.kv("NTD+NAA value with 0 / 1 / 2 tubes (beam value excluded)", vx[0], ".1f")
    rep.kv("  with 1 tube", vx[1], ".1f")
    rep.kv("  with 2 tubes", vx[2], ".1f")
    rep.kv("break-even weight of the first tube (value per tube)", vx[0] - vx[1], ".1f")
    rep.kv("break-even weight of the second tube", vx[1] - vx[2], ".1f")
    rep.kv("value of one NTD position (not capped)", val["NTD"], ".1f")
    rep.kv("unused positions with no tube: available - needed",
           p_av - cap["NTD"] - cap["NAA"], ".4f")
    # sensitivity of the optimum to the NTD demand (cap binding or not)
    rep.line()
    rows = []
    for dem in (50.0, 100.0, 150.0, 200.0, 300.0):
        a2 = dict(a)
        a2["ntd_demand_t_per_year"] = dem
        y2, val2, cap2, p2, _, _ = build(a2, s, pos)
        r = solve_lp(val2, cap2, p2, fixed_beam=1)
        lam2 = -r.ineqlin.marginals[0]
        rows.append([dem, cap2["NTD"], r.x[0], r.x[1], -r.fun, lam2])  # -r.fun already contains the fixed tube
    rep.table(["NTD t/yr", "pos needed", "NTD pos", "NAA pos", "value", "shadow"],
              rows, [".0f", ".3f", ".3f", ".3f", ".1f", ".1f"])
    rep.save("companion/ch31/expected/l_g_alloc.txt")


if __name__ == "__main__":
    main()
