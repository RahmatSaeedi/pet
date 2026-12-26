"""WE 20-4 (A): effect of a channel-gap tolerance on the hot-channel flow
(lessons e-gap and i-gap).

One inner channel of a standard element has a channel-average gap smaller
than nominal; the other channels of the element and the core network stay
as in WE 20-2 (one channel of 23 does not move the element flow by more
than a few parts in a thousand; the program checks it).

    python companion/ch20/we4_gap.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report


def hot_channel(dg: float, base=None):
    """Velocity and flow of one inner channel with gap GAP + dg, at the
    channel loss of the nominal element (and the exact re-solve)."""
    base = base or c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    nom = base["std"].channels[0]
    hot = m.Channel("hot", c.WIDTH, c.GAP + dg, c.L_CH, n=1,
                    k_in=nom.k_in, k_out=nom.k_out)
    dpc = base["dpc_std"]
    v_n = nom.velocity(dpc, rho, mu)
    v_h = hot.velocity(dpc, rho, mu)
    # exact: rebuild the element with 21 nominal + 1 hot inner channel
    s_ch, sig = c.std_channels()
    s_ch[0].n -= 1
    s_ch.append(hot)
    el = m.Path("std-hot", s_ch, a_fit=base["a_noz"], k_fit=base["k_fit"], n=1)
    q_el, dpc2 = el.split(base["dp"], rho, mu)
    v_h2 = hot.velocity(dpc2, rho, mu)
    v_n2 = nom.velocity(dpc2, rho, mu)
    return {"v_n": v_n, "v_h": v_h, "v_h_exact": v_h2, "v_n2": v_n2,
            "dpc": dpc, "dpc2": dpc2,
            "g_h": c.GAP + dg, "q_el": q_el, "q_el0": base["q_std"]}


def solve():
    # [start: solve]
    base = c.core()
    tol = c.ch20("tolerance")
    res = hot_channel(tol["gap_hot_mm"] * c.MM, base)
    g_n, g_h = c.GAP, res["g_h"]
    vr = res["v_h_exact"] / res["v_n2"]          # velocity ratio
    qr = vr * g_h / g_n                          # flow ratio of the channel
    f_bulk = 1.0 / qr                            # coolant-rise factor
    m_exp = c.model.gap_exponent(0.25)           # friction only, Blasius
    vr_fric = (m.slot_dh(c.WIDTH, g_h) / m.slot_dh(c.WIDTH, g_n)) ** m_exp
    # [end: solve]
    return base, res, vr, qr, f_bulk, vr_fric, m_exp


if __name__ == "__main__":
    base, res, vr, qr, f_bulk, vr_fric, m_exp = solve()
    r = Report()
    r.line("WE 20-4: one inner channel 0.10 mm narrower (channel average)")
    r.kv("nominal / hot gap (mm)", f"{c.GAP*1e3:.3f} / {res['g_h']*1e3:.3f}")
    r.kv("relative gap change", res["g_h"] / c.GAP - 1, ".4f")
    r.kv("D_h nominal / hot (mm)", f"{m.slot_dh(c.WIDTH, c.GAP)*1e3:.4f} / "
         f"{m.slot_dh(c.WIDTH, res['g_h'])*1e3:.4f}")
    r.kv("channel loss (kPa), element flow fixed", res["dpc"] / 1e3, ".4f")
    r.kv("channel loss (kPa), element re-solved", res["dpc2"] / 1e3, ".4f")
    r.kv("element flow change", res["q_el"] / res["q_el0"] - 1, ".2e")
    r.kv("v nominal (m/s)", res["v_n"], ".4f")
    r.kv("v hot, same channel loss (m/s)", res["v_h"], ".4f")
    r.kv("v hot, element re-solved (m/s)", res["v_h_exact"], ".4f")
    r.kv("v nominal, element re-solved (m/s)", res["v_n2"], ".4f")
    r.kv("velocity ratio v_h/v_n", vr, ".4f")
    r.kv("friction-only estimate (D_h)^(5/7)", vr_fric, ".4f")
    r.kv("exponent m = (1+b)/(2-b), b = 1/4", m_exp, ".4f")
    r.kv("flow ratio Q_h/Q_n", qr, ".4f")
    r.kv("coolant-rise factor 1/(Q_h/Q_n)", f_bulk, ".4f")
    r.line()
    r.line("Published examples, same model (channel-average gap smaller by)")
    for lab, frac in (("Woodruff 6 %", float(c.reg("hyd20.woodruff_gap")["gap_short_frac"])),
                      ("PLTEMP 0.010/0.124", 0.010 / 0.124),
                      ("Woodruff example 10 %", 0.10)):
        rr = hot_channel(-frac * c.GAP, base)
        v_ = rr["v_h_exact"] / rr["v_n2"]
        q_ = v_ * (1 - frac)
        r.kv(f"  {lab}: v ratio, rise factor", f"{v_:.4f}  {1/q_:.4f}")
    r.kv("Woodruff fb for 10 % (xi 0.2), formula", (1 / 0.9) ** (3 / 1.8), ".4f")
    pg = c.reg("hyd20.pltemp_gap")
    ratio = pg["channel_in"] / (pg["channel_in"] - pg["tol_in"])
    r.kv("PLTEMP spacing ratio t_nc/t_hc (published 1.09)", ratio, ".4f")
    r.kv(f"PLTEMP F_bulk = ratio^(3/(2-xi)), xi {pg['xi']}", ratio ** (3 / (2 - pg["xi"])), ".4f")
    r.save("companion/ch20/expected/we4_gap.txt")
