r"""Lessons d-pipe, d-motion, d-shot (pneumatic transfer, concept).
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_pneu.py"""
import math
import common as c
import model as m
from homayoun.report import Report

PNE = c.PNE
D, L, Ac = c.D_TUBE, PNE["L_m"], c.A_TUBE
F_c = PNE["friction_N"]
dp_net = c.DP_PA - F_c / Ac
rho = m.density_ideal(c.P0 + 0.5 * dp_net, PNE["T_K"], c.M_AIR * 1e-3, c.R)

# ------------------------------------------------------------- d-pipe
r = Report()
r.line("Steady speed in the line (A-1106; bore from Chapter 26 A-503)")
# [start: steady]
u, f, re = m.steady_speed(dp_net, L, D, rho, c.MU, PNE["k_loss"],
                          c.M20.f_blasius)
t_ss = L / u
# [end: steady]
r.kv("bore D", D * 1000, ".1f", "mm")
r.kv("flow area", Ac * 1e4, ".4f", "cm2")
r.kv("mean pressure in the line", (c.P0 + 0.5 * dp_net) / 1e5, ".4f", "bar")
r.kv("mean air density", rho, ".4f", "kg/m3")
r.kv("available pressure difference", c.DP_PA, ".0f", "Pa")
r.kv("capsule friction as pressure", F_c / Ac, ".1f", "Pa")
r.kv("net pressure for the line", dp_net, ".1f", "Pa")
r.kv("steady speed u", u, ".3f", "m/s")
r.kv("Reynolds number", re, ".4g")
r.kv("Blasius friction factor f", f, ".5f")
r.kv("f L / D", f * L / D, ".3f")
r.kv("steady travel time L/u", t_ss, ".3f", "s")
r.kv("Mach number u / 343 m/s", u / 343.0, ".4f")
# compressible isothermal route: compare the MASS FLUX, which is the same all along the line
p1 = c.P0 + dp_net
G_c = m.compressible_flux(p1, c.P0, L, D, f, PNE["T_K"], c.M_AIR * 1e-3, c.R, PNE["k_loss"])
r.kv("mass flux, incompressible rho u", rho * u, ".3f", "kg/(m2 s)")
r.kv("mass flux, isothermal compressible", G_c, ".3f", "kg/(m2 s)")
r.kv("ratio compressible / incompressible", G_c / (rho * u), ".4f")
r.kv("exit speed of the compressible line", G_c / (c.P0 * c.M_AIR * 1e-3 / (c.R * PNE["T_K"])), ".3f", "m/s")
r.line()
rows = []
for dpb in (0.1, 0.2, 0.35, 0.5, 0.7):
    dpn = dpb * 1e5 - F_c / Ac
    rr_ = m.density_ideal(c.P0 + 0.5 * dpn, PNE["T_K"], c.M_AIR * 1e-3, c.R)     # the density follows the pressure of the row
    uu, ff, rr = m.steady_speed(dpn, L, D, rr_, c.MU, PNE["k_loss"], c.M20.f_blasius)
    rows.append([dpb, rr_, uu, L / uu])
SPEED = rows
r.table(["dp bar", "rho kg/m3", "u m/s", "L/u s"], rows, [".2f", ".3f", ".2f", ".2f"])


def u_net(net):
    """Steady speed for a net pressure, with the density of that pressure."""
    rr_ = m.density_ideal(c.P0 + 0.5 * net, PNE["T_K"], c.M_AIR * 1e-3, c.R)
    return m.steady_speed(net, L, D, rr_, c.MU, PNE["k_loss"], c.M20.f_blasius)[0]


lo_, hi_ = 1.0, 20.0
for _ in range(60):
    x_ = 0.5 * (lo_ + hi_)
    lo_, hi_ = (x_, hi_) if u_net(x_ * dp_net) < 2 * u else (lo_, x_)
TWICE = 0.5 * (lo_ + hi_)
r.kv("net pressure for twice the speed, times", TWICE, ".2f")
r.kv("   if the density stayed the same", 2 ** 1.75, ".2f")
r.kv("speed at 0.70 bar over speed at 0.35 bar", rows[4][2] / rows[2][2], ".2f")
r.kv("wall share of the loss, (f L/D)/(f L/D + K)", 100 * (f * L / D) / (f * L / D + PNE["k_loss"]), ".0f", "%")
r.kv("smallest pressure that moves the capsule", F_c / Ac, ".0f", "Pa")
if __name__ == "__main__":
    r.save(c.out("l_pipe"))

# ------------------------------------------------------------- d-motion
r = Report()
r.line("Acceleration along the line: M dv/dt = F0 - k v^2")
# [start: motion]
m_air = rho * Ac * L
M_eff = PNE["capsule_mass_g"] * 1e-3 + m_air
F0 = c.DP_PA * Ac - F_c
k = Ac * rho * (f * L / D + PNE["k_loss"]) / 2.0
v_ss, tau = m.transit_params(M_eff, F0, k)
t_cf = m.transit_time(M_eff, F0, k, L)
t_rk = m.transit_time_rk4(M_eff, F0, k, L)
# [end: motion]
r.kv("capsule mass", PNE["capsule_mass_g"], ".1f", "g")
r.kv("air column mass rho A L", m_air * 1000, ".2f", "g")
r.kv("effective mass M", M_eff * 1000, ".2f", "g")
r.kv("driving force F0", F0, ".4f", "N")
r.kv("quadratic coefficient k", k, ".6f", "kg/m")
r.kv("v_ss from F0 and k", v_ss, ".3f", "m/s")
r.kv("time constant tau", tau, ".4f", "s")
r.kv("k L / M", k * L / M_eff, ".3f")
r.kv("transit time, closed form", t_cf, ".4f", "s")
r.kv("steady travel L/v_ss", L / v_ss, ".4f", "s")
r.kv("penalty t - L/v_ss", t_cf - L / v_ss, ".4f", "s")
r.kv("tau ln 2", tau * math.log(2), ".4f", "s")
r.kv("transit time, RK4 dt 1e-4 s", t_rk, ".4f", "s")
r.kv("capsule share of kinetic energy", 100 * PNE["capsule_mass_g"] * 1e-3 / M_eff, ".1f", "%")
r.kv("capsule arrival energy 0.5 m v^2", 0.5 * PNE["capsule_mass_g"] * 1e-3 * v_ss ** 2, ".4f", "J")
x_half = (M_eff / k) * math.log(math.cosh(1.0))
r.kv("distance in the first tau", x_half, ".3f", "m")
r.kv("distance to 99 % of v_ss (tanh 2.65)", (M_eff / k) * math.log(math.cosh(math.atanh(0.99))), ".3f", "m")
if __name__ == "__main__":
    r.save(c.out("l_motion"))

# ------------------------------------------------------------- d-shot
r = Report()
r.line("One shot: air, cycle and the book's other transit numbers")
t_out = t_cf
r.kv("round trip, this model (both ways equal)", 2 * t_cf, ".3f", "s")
r.kv("Chapter 26 transit out (A-503)", c.CH26["t_in_s"], ".1f", "s")
r.kv("Chapter 26 transit back (A-503)", c.CH26["t_out_s"], ".1f", "s")
r.kv("Chapter 26 round trip", c.CH26["t_in_s"] + c.CH26["t_out_s"], ".1f", "s")
r.kv("model / Chapter 26 round trip", 2 * t_cf / (c.CH26["t_in_s"] + c.CH26["t_out_s"]), ".3f")
# length that would give the Chapter 26 outward time at the same dp
def t_for_L(LL):
    rho_ = rho
    uu, ff, rr = m.steady_speed(c.DP_PA - F_c / Ac, LL, D, rho_, c.MU, PNE["k_loss"], c.M20.f_blasius)
    Me = PNE["capsule_mass_g"] * 1e-3 + rho_ * Ac * LL
    kk = Ac * rho_ * (ff * LL / D + PNE["k_loss"]) / 2.0
    return m.transit_time(Me, c.DP_PA * Ac - F_c, kk, LL)
lo, hi = 10.0, 400.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if t_for_L(mid) < c.CH26["t_in_s"]:
        lo = mid
    else:
        hi = mid
r.kv("length with t_out = 4 s at same dp", 0.5 * (lo + hi), ".1f", "m")


def t_for_dp(dp_bar):
    dpa = dp_bar * 1e5
    dpn = dpa - F_c / Ac
    rho_ = m.density_ideal(c.P0 + 0.5 * dpn, PNE["T_K"], c.M_AIR * 1e-3, c.R)
    uu, ff, rr = m.steady_speed(dpn, L, D, rho_, c.MU, PNE["k_loss"], c.M20.f_blasius)
    Me = PNE["capsule_mass_g"] * 1e-3 + rho_ * Ac * L
    kk = Ac * rho_ * (ff * L / D + PNE["k_loss"]) / 2.0
    return m.transit_time(Me, dpa * Ac - F_c, kk, L)


def dp_for_time(target, top=0.35):
    a, b = 0.0105, top
    for _ in range(80):
        mid_ = 0.5 * (a + b)
        if t_for_dp(mid_) > target:
            a = mid_
        else:
            b = mid_
    return 0.5 * (a + b)


r.kv("net pressure for half the time, times", (dp_for_time(t_cf / 2, 5.0) * 1e5 - F_c / Ac) / dp_net, ".2f")
r.kv("dp with t_out = 4 s at L = 60 m", dp_for_time(c.CH26["t_in_s"]), ".4f", "bar")
r.kv("dp with t_back = 6 s at L = 60 m", dp_for_time(c.CH26["t_out_s"]), ".4f", "bar")
r.kv("kinetic energy of capsule plus air at v_ss", 0.5 * (PNE["capsule_mass_g"] * 1e-3 + rho * Ac * L) * v_ss ** 2, ".2f", "J")
r.line()
r.kv("free air per round trip", c.SHOT_FREE_L, ".2f", "L")
r.kv("shots per hour", PNE["shots_h"], ".0f")
r.kv("free air per minute from shots", c.SHOT_FREE_L * PNE["shots_h"] / 60, ".3f", "L/min")
vol_tube = Ac * L * 1000
r.kv("tube volume", vol_tube, ".2f", "L")
r.kv("pressure-energy of one shot (dp * V)", c.DP_PA * Ac * L, ".1f", "J")
r.kv("capsule kinetic energy at v_ss", 0.5 * PNE["capsule_mass_g"] * 1e-3 * v_ss ** 2, ".4f", "J")
r.kv("ratio (most of it is friction heat)", c.DP_PA * Ac * L / (0.5 * PNE["capsule_mass_g"] * 1e-3 * v_ss ** 2), ".0f")
rows = []
for Ls in (30.0, 60.0, 120.0):
    rows.append([Ls, t_for_L(Ls)])
r.line()
r.table(["L m", "t_one_way s"], rows, [".0f", ".3f"])
if __name__ == "__main__":
    r.save(c.out("l_shot"))
