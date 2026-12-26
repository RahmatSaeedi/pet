r"""Lessons f: the depth filter and its beta ratio (f), the pressure drop across a
clogging filter (f2).  Outputs expected/l_f_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report

RB = c.RESIN55
Q_P, ETA55 = RB["bypass_flow_m3_h"], RB["removal_eff"]
Q = Q_P / 3600.0
RET = c.GRIESS_FACTS["value"]["retained_fraction"]
M_BOE = c.M_AL + 2.0 * c.M_O + c.M_H


def particles_per_day() -> dict:
    """Mass of oxide that leaves the plate surface per day when the clad corrodes at the
    uniform rate of A-985: all aluminium that reacts becomes boehmite; the share NOT
    retained on the surface (1 - retained) goes to the water as particles."""
    cb = c.corrosion_budget()
    ox = cb["mol_d"] * M_BOE
    return dict(oxide_g_d=ox, particles_g_d=ox * (1.0 - RET), cb=cb)


def filt():
    r = Report()
    r.line("Lesson f: depth filtration, beta ratio and efficiency (A-990)")
    lam, L = c.FIL["lam_f_per_cm"], c.FIL["depth_cm"]
    beta = m.beta_from_filter(lam, L)
    eta = m.efficiency_from_beta(beta)
    r.kv("filter coefficient lambda_f", lam, ".2f", "1/cm")
    r.kv("depth of the bed", L, ".2f", "cm")
    r.kv("fraction passing exp(-lambda L)", math.exp(-lam * L), ".5f")
    r.kv("beta = N_in / N_out", beta, ".3f")
    r.kv("efficiency 1 - 1/beta", eta, ".5f")
    r.line()
    r.line("depth of bed needed for a given beta (same lambda_f)")
    for b in (2.0, 20.0, 75.0, 200.0, 1000.0):
        r.line(f"  beta {b:7.0f}: depth {math.log(b) / lam:6.3f} cm  efficiency {m.efficiency_from_beta(b):.5f}")
    r.line()
    r.line("the pool, Chapter 55's flow, this filter (efficiency per pass as above)")
    for name, V in c.VOLUMES:
        k = m.removal_rate_per_s(eta, Q, V) * 3600.0
        t90 = math.log(10.0) / k
        r.line(f"  {name:9s} V {V:6.1f} m3: k {k:.5f} 1/h  e-fold {1 / k:6.2f} h  10x {t90:6.2f} h")
    p = particles_per_day()
    r.line()
    r.line("the particles to catch (corrosion at A-985, boehmite, unretained share)")
    r.kv("Al reacted", p["cb"]["mol_d"], ".4f", "mol/d")
    r.kv("molar mass AlOOH", M_BOE, ".3f", "g/mol")
    r.kv("oxide formed", p["oxide_g_d"], ".4f", "g/d")
    r.kv("retained fraction (Chapter 24)", RET, ".2f")
    r.kv("oxide released to the water", p["particles_g_d"], ".4f", "g/d")
    for name, V in c.VOLUMES:
        S = p["particles_g_d"] / 86400.0                         # g/s
        C = m.steady_concentration(S, m.removal_rate_per_s(eta, Q, V), 0.0, V)
        r.kv(f"  steady suspended oxide, {name}", C * 1e3, ".3f", "mg/m3")
    r.line("(equal for both volumes: C = S/(eta Q); a settling sink would lower it)")
    r.save(c.out("l_f_filter"))
    return dict(beta=beta, eta=eta, particles=p)


def dp():
    r = Report()
    r.line("Lesson f2: Darcy pressure drop, clean and with a cake (A-990)")
    A, Lb, k = c.FIL["area_m2"], c.FIL["bed_mm"] * 1e-3, c.FIL["k_clean_m2"]
    mu, alpha = c.visc(c.T_POOL), c.FIL["alpha_cake_m_kg"]
    q = Q / A
    r.kv("flow", Q_P, ".2f", "m3/h")
    r.kv("filter area", A, ".2f", "m2")
    r.kv("face velocity q = Q/A", q * 1e3, ".4f", "mm/s")
    d0 = m.darcy_dp_Pa(mu, q, Lb, k)
    r.kv("clean pressure drop mu q L / k", d0 / 1e3, ".3f", "kPa")
    r.line()
    p = particles_per_day()
    r.kv("captured mass rate (all the released oxide)", p["particles_g_d"], ".4f", "g/d")
    r.line("cake mass per area  m/A, its pressure drop, and the total")
    r.line("days   m/A g/m2   dp cake kPa   dp total kPa   ratio to clean")
    for d in (30, 100, 365, 730):
        mA = p["particles_g_d"] * d / A / 1e3           # kg/m2
        dc = m.cake_dp_Pa(mu, q, alpha, mA)
        r.line(f"{d:5d}  {mA * 1e3:9.3f}  {dc / 1e3:11.3f}  {(d0 + dc) / 1e3:12.3f}  {(d0 + dc) / d0:11.3f}")
    mA2 = d0 / (mu * q * alpha)
    r.line()
    r.kv("cake mass per area that doubles the drop", mA2 * 1e3, ".3f", "g/m2")
    r.kv("= mass on the whole filter", mA2 * A * 1e3, ".3f", "g")
    r.kv("days to that mass", mA2 * A * 1e3 / p["particles_g_d"], ".1f", "d")
    r.line()
    r.line("flow through a fixed pump (more flow, same filter): dp ~ q")
    for f in (0.5, 1.0, 2.0):
        r.line(f"  flow x{f:3.1f}: clean drop {d0 * f / 1e3:7.3f} kPa")
    r.save(c.out("l_f_dp"))
    return dict(d0=d0, days_double=mA2 * A * 1e3 / p["particles_g_d"])


if __name__ == "__main__":
    filt()
    dp()
