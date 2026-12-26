r"""Lessons h (Legionella control as engineering): drift, washout, dead legs.

Everything here is a classroom model of PHYSICS.  No threshold, counting limit or treatment
concentration of any regulation appears; the doubling time is a classroom value (A-967)."""
from __future__ import annotations

import math

import common as c
import model as m
from homayoun.report import Report

A = c.AIR


def out(name):
    return f"companion/ch49/expected/{name}.txt"


# [start: drift]
@c.memo
def drift(save=False):
    E = c.WAT["drift_carry_fraction"]
    U = c.ELIM["air_speed_m_s"]
    w = c.ELIM["gap_mm"] * 1e-3
    R = c.ELIM["bend_radius_mm"] * 1e-3
    ang = math.radians(c.ELIM["bend_angle_deg"])
    nb = int(c.ELIM["n_bends"])
    mu = c.ELIM["mu_air_Pa_s"]
    rho_w = c.water(c.T_SEC_IN, "rho")
    ds, fr = c.ELIM["droplet_diameter_um"], c.ELIM["droplet_mass_fraction"]
    assert abs(sum(fr) - 1.0) < 1e-12
    T_K = c.TDB + 273.15
    w_d = c.w_for_wetbulb(c.TWB, c.TDB)
    RH = A.rh_from_w(c.TDB, w_d)
    ps = c.psat(c.TDB)
    rows, removed, escaping = [], 0.0, []
    for d_um, f in zip(ds, fr):
        d = d_um * 1e-6
        cap, eta1, dx = m.eliminator_capture(d, U, R, ang, w, nb, rho_w, mu)
        t_ev = m.droplet_life(d, T_K, rho_w, c.ELIM["D_vapour_air_m2_s"], ps, RH, c.M_W, c.R_UNIV)
        rows.append([d_um, m.tau_p(d, rho_w, mu) * 1e3, dx * 1e3, eta1, cap, t_ev])
        removed += f * cap
        escaping.append(f * (1.0 - cap))
    esc = sum(escaping)
    small = sum(e for d_um, e in zip(ds, escaping) if d_um <= 20.0)
    # drift in kg/s: carried-over fraction of the circulating water, times what the eliminator lets through
    D = E * c.M_SEC * esc
    D_no_elim = E * c.M_SEC
    # a first-order sensitivity: one more bend
    rem4 = sum(f * m.eliminator_capture(d_um * 1e-6, U, R, ang, w, nb + 1, rho_w, mu)[0] for d_um, f in zip(ds, fr))
    res = {"rows": rows, "removed": removed, "escape": esc, "D": D, "D_no_elim": D_no_elim,
           "small_share": small / esc, "removed_extra_bend": rem4, "RH": RH, "tau_gap_ratio": None}
    if save:
        r = Report()
        r.line("Chapter 49, lesson h2: a teaching drift eliminator (first-order model)")
        r.kv("air speed U", U, ".2f", "m/s")
        r.kv("gap w, bend radius R, bends", f"{w*1e3:.0f} mm, {R*1e3:.0f} mm, {nb}", "", "")
        r.kv("bend angle", c.ELIM["bend_angle_deg"], ".0f", "deg")
        r.kv("carried-over fraction of L", E * 100, ".2f", "%")
        r.line()
        r.table(["d um", "tau ms", "shift mm", "1 bend", f"{nb} bends", "life s"], rows,
                [".0f", ".3f", ".3f", ".4f", ".4f", ".3f"])
        r.line(f"(life = time to evaporate fully in air at RH {RH*100:.1f} %, d-squared law)")
        r.line()
        r.kv("mass removed by the eliminator", removed * 100, ".3f", "%")
        r.kv("mass escaping", esc * 100, ".3f", "%")
        r.kv("of the escaping mass: d <= 20 um", res["small_share"] * 100, ".2f", "%")
        r.kv("drift without eliminator", D_no_elim, ".4f", "kg/s")
        r.kv("drift with eliminator", D, ".5f", "kg/s")
        r.kv("drift / circulating water", D / c.M_SEC * 100, ".5f", "%")
        r.kv("removal with one more bend", rem4 * 100, ".3f", "%")
        r.save(out("l_h_drift"))
    return res
# [end: drift]


# [start: washout]
@c.memo
def washout(save=False):
    import s49_g
    cyc = s49_g.cycles()
    C = c.WAT["cycles_list"][2]
    row = [r_ for r_ in cyc["rows"] if abs(r_[0] - C) < 1e-9][0]
    B, Dk = row[1], cyc["D"]
    V = c.WAT["system_volume_m3"] * c.water(c.T_SEC_IN, "rho")       # kg
    dil = m.washout_rate(B, Dk, V)                                    # 1/s
    td = c.BIO["doubling_time_h_classroom"] * 3600.0
    mu = math.log(2.0) / td
    res = {"C": C, "B": B, "D": Dk, "V": V, "dil": dil, "mu": mu, "ratio": mu / dil, "t_dil_h": 1 / dil / 3600.0,
           "B_needed": mu * V - Dk}
    if save:
        r = Report()
        r.line("Chapter 49, lesson h: can dilution wash a population out? (classroom)")
        r.kv("cycles of concentration used", C, ".1f", "")
        r.kv("blowdown B", B, ".4f", "kg/s")
        r.kv("drift D", Dk, ".5f", "kg/s")
        r.kv("water in the circuit", V, ".0f", "kg")
        r.kv("dilution rate (B+D)/V", dil, ".3e", "1/s")
        r.kv("dilution time 1/dil", res["t_dil_h"], ".1f", "h")
        r.kv("classroom doubling time (A-967)", c.BIO["doubling_time_h_classroom"], ".1f", "h")
        r.kv("growth rate mu = ln2/t_d", mu, ".3e", "1/s")
        r.kv("mu / dilution rate", res["ratio"], ".1f", "")
        r.kv("blowdown that WOULD wash out", res["B_needed"], ".1f", "kg/s")
        r.kv("that blowdown / evaporation", res["B_needed"] / cyc["E"], ".1f", "")
        r.save(out("l_h_washout"))
    return res
# [end: washout]


# [start: dead]
@c.memo
def deadleg(save=False):
    D = c.BIO["dead_leg_diameter_m"]
    L = c.BIO["dead_leg_length_m"]
    U = c.BIO["dead_leg_U_W_m2K"]
    T0, Ta = c.BIO["leg_start_C"], c.BIO["ambient_C"]
    rho, cp = c.water(30.0, "rho"), c.water(30.0, "cp")
    tau = m.leg_cooling_time_constant(rho, cp, D, U)
    rows = [[t, m.leg_temperature(t * 3600.0, T0, Ta, tau)] for t in (0.5, 1.0, 2.0, 6.0, 12.0, 24.0)]
    Dm = c.BIO["molecular_diffusivity_m2_s"]
    t_diff = L * L / Dm
    t_diff_D = D * D / Dm
    res = {"tau_h": tau / 3600.0, "rows": rows, "t_diff_s": t_diff, "t_diff_a": t_diff / (365.25 * 86400),
           "t_diff_D_h": t_diff_D / 3600.0, "T_after_1h": rows[1][1], "tau": tau}
    if save:
        r = Report()
        r.line("Chapter 49, lesson h3: a stagnant leg (classroom numbers)")
        r.kv("diameter, length", f"{D*1e3:.0f} mm, {L:.1f} m", "", "")
        r.kv("overall coefficient U (assumed)", U, ".1f", "W/(m2 K)")
        r.kv("rho cp D / (4 U) = tau", tau, ".0f", "s")
        r.kv("tau", tau / 3600.0, ".2f", "h")
        r.line()
        r.table(["t h", "T leg C"], rows, [".1f", ".2f"])
        r.line()
        r.kv("molecular diffusivity (assumed)", Dm, ".1e", "m2/s")
        r.kv("diffusion time over the leg L^2/D", t_diff, ".3e", "s")
        r.kv("  = years", res["t_diff_a"], ".1f", "a")
        r.kv("diffusion time over one diameter", res["t_diff_D_h"], ".1f", "h")
        r.save(out("l_h_dead"))
    return res
# [end: dead]


if __name__ == "__main__":
    drift(True)
    washout(True)
    deadleg(True)
    print("l_h: ok")
