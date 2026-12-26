"""Lessons g (natural-circulation loop, HRR core, limits): l_ncloop,
l_nccore, l_nclimits. Simple loop A-426; core path A-423 (hydraulics TO BE
REPLACED BY NAME with the Ch 20/21 hand-over)."""
import math

import numpy as np
from scipy import optimize

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

# --------------------------------------------------------------- l_ncloop
sl = c.ch22("simple_loop")
H, D, L, K = float(sl["H_m"]), float(sl["D_m"]), float(sl["L_m"]), float(sl["K_sum"])
Tc = float(sl["T_cold_C"])
A = math.pi * D ** 2 / 4
rho = c.water(Tc, "rho")
cp = c.water(Tc, "cp")
mu = c.water(Tc, "mu")
beta = c.beta_water(Tc + 2.5)


def loop_W(P):
    """Exact balance with the NIST densities and f(Re): g (rho_c - rho_h) H
    = (f L/D + K) W^2/(2 rho A^2), rho_h at the hot-leg temperature."""
    def g(W):
        Th = Tc + P / (W * cp)
        Re = W * D / (A * mu)
        f = 64.0 / Re if Re < 2300 else m.f_blasius(Re)
        return m.G * (rho - c.water(min(Th, 100.0), "rho")) * H - (f * L / D + K) * W * W / (2 * rho * A * A)
    return optimize.brentq(g, 1e-5, 50.0, xtol=1e-12)


r = Report()
r.line("Natural circulation in a simple teaching loop")
r.kv("height between thermal centres H", H, ".1f", "m")
r.kv("pipe D, length L, sum of K", f"{D:.3f} m, {L:.1f} m, {K:.1f}")
r.kv("flow area A", A, ".5f", "m2")
r.kv("cold-leg rho, cp; beta at Tc + 2.5 C", f"{rho:.2f}, {cp:.0f}, {beta:.3e}")
P = 10e3
f0 = 0.03
Kt = f0 * L / D + K
W1 = m.nc_flow_turbulent(P, beta, rho, cp, H, Kt / A ** 2)
Re1 = W1 * D / (A * mu)
f1 = m.f_blasius(Re1)
Kt2 = f1 * L / D + K
W2 = m.nc_flow_turbulent(P, beta, rho, cp, H, Kt2 / A ** 2)
r.line(f"hand iteration at P = {P/1e3:.0f} kW:")
r.kv("  guess f = 0.03: K_total", Kt, ".3f")
r.kv("  W from the cube-root formula", W1, ".4f", "kg/s")
r.kv("  Re, then Blasius f", f"{Re1:.0f}, {f1:.4f}")
r.kv("  K_total again, W again", f"{Kt2:.3f}, {W2:.4f} kg/s")
r.kv("  loop temperature rise P/(W cp)", P / (W2 * cp), ".2f", "K")
r.kv("  velocity", W2 / (rho * A), ".4f", "m/s")
r.kv("exact balance (NIST densities, f(Re))", loop_W(P), ".4f", "kg/s")
r.save(c.out("l_ncloop_a"))
r = Report()
rows = []
for Pk in sl["P_kW"]:
    Pw = float(Pk) * 1e3
    W = loop_W(Pw)
    rows.append([float(Pk), W, Pw / (W * cp), W * D / (A * mu)])
r.table(["P kW", "W kg/s", "rise K", "Re"], rows, [".0f", ".4f", ".2f", ".0f"])
x = np.log([q[0] for q in rows]); y = np.log([q[1] for q in rows])
r.kv("log-log slope d ln W / d ln P", float(np.polyfit(x, y, 1)[0]), ".3f")
r.kv("  turbulent theory (Blasius f ~ W^-1/4)", 1.0 / 2.75, ".3f")
r.kv("  quadratic-only theory", 1.0 / 3.0, ".3f")
r.save(c.out("l_ncloop_b"))

# --------------------------------------------------------------- l_nccore
core = c.Core()
th = core.thermal()
fd = th["fd"]
hist = c.load_csv("history")


def h_at(t):
    if t <= 0:
        return float(hist[0, 2])
    return float(np.exp(np.interp(np.log(t), np.log(hist[1:, 0]), np.log(hist[1:, 2]))))


F_RL = float(data.reg("hrr.hcf_radial_local"))
F_z = float(data.reg("hrr.hcf_axial"))
F_E = float(data.reg("hrr.hcf_engineering"))
r = Report()
r.line("Natural circulation through the HRR core (upward, via the flapper)")
r.line("decay power after the Ch 14 cycle; all of it into the channel water,")
r.line(f"the plate share (1 - fd) = {1 - th['fd']:.3f} through the plate surface")
rows = []
pts = []
for lab, t in [("1 min", 60.0), ("10 min", 600.0), ("1 h", 3600.0),
               ("10 h", 36000.0), ("1 d", 86400.0), ("1 week", 604800.0)]:
    Pd = h_at(t) * c.P_NOM
    nc = core.nc_steady(Pd)
    q2 = Pd * (1 - th["fd"]) / core.area
    h = core.h_film(-nc["W"], nc["Tc"])
    Tw = nc["To"] + q2 / h
    Tw_hot = core.Tpool + F_RL * F_E * nc["dT"] + F_RL * F_z * F_E * q2 / h
    rows.append([lab, Pd / 1e3, nc["W"], nc["v"] * 1e3, nc["dT"], Tw, Tw_hot])
    pts.append([Pd, nc["W"]])
r.table(["t", "P kW", "W kg/s", "v mm/s", "rise K", "Tw C", "Tw hot C"], rows,
        ["", ".1f", ".3f", ".2f", ".2f", ".1f", ".1f"])
r.line("(Tw: wall at the outlet of the mean channel, outlet + mean plate flux / h;")
r.line(" Tw hot: with the benchmark")
r.line(" hot-channel factors as in Ch 13's teaching estimate)")
pts = np.array(pts)
sl_ = np.polyfit(np.log(pts[:, 0]), np.log(pts[:, 1]), 1)[0]
r.kv("log-log slope d ln W / d ln P", float(sl_), ".3f")
r.save(c.out("l_nccore_a"))
r = Report()
nc = core.nc_steady(0.0111 * c.P_NOM)
Wl = nc["W"]
dpf = abs(core.dp_resist(-Wl, nc["Tc"]))
Re = core.reynolds(Wl, nc["Tc"])
fr = m.f_laminar_rect(Re, core.aspect) * core.L / core.Dh
Kf = core.K_fl * (core.A / core.A_fl) ** 2
r.line("where the resistance sits at P/P0 = 0.0111:")
r.kv("  channel friction f L/Dh", fr, ".1f")
r.kv("  form losses K_form (Ch 20)", core.K_form, ".2f")
r.kv("  flapper K (A/A_fl)^2", Kf, ".2f")
r.kv("  total pressure loss", dpf, ".2f", "Pa")
r.save(c.out("l_nccore_b"))
write_csv(c.csv("ncflow"), ["P_kW", "W_core", "rise_core"],
          [[P / 1e3, core.nc_steady(P)["W"], core.nc_steady(P)["dT"]]
           for P in np.logspace(3.5, 5.9, 30)])

# ------------------------------------------------------------ l_nclimits
pool = c.ch22("pool")
sat = data.reg("water22.nist_saturation")
z_top = float(pool["core_top_depth_m"])
r = Report()
r.line("Physical limits of the picture (no limits of any facility)")
p_atm = 1.01325e5
for lab, z in [("pool surface", 0.0), ("core top", z_top), ("core mid-plane", z_top + core.H / 2)]:
    p = p_atm + c.water(40.0, "rho") * m.G * z
    Ts = float(np.interp(p / 1e5, sat["p_bar"], sat["T_C"]))
    r.kv(f"{lab}: pressure, T_sat", f"{p/1e5:.4f} bar, {Ts:.2f} C")
r.save(c.out("l_nclimits_a"))
r = Report()
r.line("Hot and average channel in parallel (same plenum pressures)")


def channel(P_ch, dp_pl):
    """Upward flow w of one channel with power P_ch when the plenums impose
    dp_pl: buoyancy(w) - resistance(w) = dp_pl (per channel, A1)."""
    cp_ = c.water(core.Tpool, "cp")

    def g(w):
        dT = P_ch / (w * cp_)
        Tm, To = core.Tpool + dT / 2, core.Tpool + dT
        W = w * core.n
        return core.buoyancy(Tm, To, True) - abs(core.dp_resist(-W, Tm, flapper=False)) - dp_pl
    return optimize.brentq(g, 1e-9, 1.0, xtol=1e-14)


P_avg = 0.0111 * c.P_NOM / core.n
ncs = core.nc_steady(0.0111 * c.P_NOM)
Kf_dp = core.K_fl * ncs["W"] ** 2 / (2 * c.water(ncs["Tc"], "rho") * core.A_fl ** 2)
w_avg = channel(P_avg, Kf_dp)
rows = []
for fac in (1.0, 1.2, 1.4, 1.68):
    w = channel(P_avg * fac, Kf_dp)
    rows.append([fac, w / w_avg, P_avg * fac / (w * c.water(core.Tpool, "cp")),
                 fac / (w / w_avg)])
r.table(["power x", "flow x", "rise K", "rise x"], rows, [".2f", ".3f", ".2f", ".3f"])
r.line("(flapper pressure loss shared; per-channel friction as in l_nccore)")
r.save(c.out("l_nclimits_b"))
r = Report()
h20 = core.h20
r.line("Ch 20 hand-over, forced flow: a channel 0.10 mm narrower")
r.kv("  gap tolerance", float(h20["gap_tolerance_mm"]), ".2f", "mm")
r.kv("  velocity ratio", float(h20["velocity_ratio_hot"]), ".4f")
r.kv("  flow ratio", float(h20["flow_ratio_hot"]), ".4f")
r.kv("  coolant-rise factor", float(h20["coolant_rise_factor_hot"]), ".4f")
r.save(c.out("l_nclimits_c"))
