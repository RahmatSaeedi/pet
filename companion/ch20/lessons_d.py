"""Chapter 20, lesson group d and WE 20-1: local losses, the ANL check and
the pressure drop of one standard assembly.

    python companion/ch20/lessons_d.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report, write_csv

OUT = "companion/ch20/expected/"


def losses():
    r = Report()
    sig = c.GAP / (c.GAP + c.T_PLATE)
    r.line("Lessons d-expansion, d-contraction: loss coefficients")
    r.kv("cell open fraction sigma_p", sig, ".4f")
    r.kv("Borda-Carnot K_e = (1-sigma)^2", m.k_expansion(sig), ".4f")
    r.kv("static pressure rise 2 sigma (1-sigma)", 2 * sig * (1 - sig), ".4f")
    r.kv("Weisbach mu at sigma_p", m.cc_weisbach(sig), ".4f")
    r.kv("contraction K_c = (1/mu - 1)^2", m.k_contraction(sig), ".4f")
    r.kv("K_c for sigma -> 0", m.k_contraction(0.0), ".4f")
    r.kv("sharp orifice in a wall 1/mu^2 (mu 0.63)", 1 / 0.63 ** 2, ".4f")
    r.line()
    r.table(["sigma", "mu", "K_c", "K_e", "K_e on v2"],
            [[s, m.cc_weisbach(s), m.k_contraction(s), m.k_expansion(s),
              m.k_expansion(s) / s ** 2] for s in (0.1, 0.3, 0.5, 0.6371, 0.8, 0.9)],
            [".4f", ".4f", ".4f", ".4f", ".4f"])
    r.save(OUT + "l_losses.txt")


def anl_check():
    """Rebuild ANL's reference channel pressure drop (TECDOC-233 Eq. 10)."""
    a = c.reg("hyd20.anl_th_10mw")
    tw, W, L = a["channel_mm"] * 1e-3, a["channel_width_cm"] * 1e-2, a["Lc_cm"] * 1e-2
    rho, mu, U = a["rho"], a["mu"], a["v_ms"]
    de = 2 * tw / (1 + tw / W)
    re = rho * U * de / mu
    f = m.f_blasius(re)                     # = 4 x 0.0791 Re^-0.25
    q_el = 0.36 * a["plates"] * U * W * 100 * tw * 100
    te = 8.0e-2                             # element depth te (Table A26)
    sig = a["plates"] * tw / te             # Ac/Ao assumed (U-192)
    dyn = m.dyn(rho, U)
    parts = {"entrance K 0.5": a["K_in"], "friction": f * L / de,
             "exit (1 - sigma)^2": m.k_expansion(sig)}
    r = Report()
    r.line("Lesson d-chain: rebuilding ANL's reference channel (TECDOC-233)")
    r.kv("D_e = 2 tw/(1 + tw/W) (cm)", de * 100, ".4f")
    r.kv("Re", re, ".0f")
    r.kv("Darcy f (Blasius = 4 x Fanning)", f, ".5f")
    r.kv("flow per element 0.36 N U W tw (m3/h)", q_el, ".2f")
    r.kv("x 28 elements (m3/h)", 28 * q_el, ".1f")
    r.kv("assumed Ac/Ao = N tw / te", sig, ".4f")
    r.kv("dynamic pressure (Pa)", dyn, ".1f")
    for k, v in parts.items():
        r.kv("  K " + k, v, ".4f")
    tot = sum(parts.values()) * dyn
    r.kv("friction loss (bar)", parts["friction"] * dyn / 1e5, ".4f")
    r.kv("total channel loss (bar)", tot / 1e5, ".4f")
    r.kv("published: friction ~0.17, total (bar)", a["dp_channel_bar"], ".3f")
    r.kv("relative difference total", tot / 1e5 / a["dp_channel_bar"] - 1, ".4f")
    r.save(OUT + "l_anl.txt")


def we1():
    """WE 20-1: pressure drop through one standard assembly at its network
    flow; every term separately, then the pressure along the path."""
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    q = base["q_std"]
    ch = base["std"].channels[0]
    v = ch.velocity(base["dpc_std"], rho, mu)
    v_box = q / c.BOX_AREA
    v_noz = q / base["a_noz"]
    fp = base["fit_parts"]
    re = m.reynolds(rho, v, ch.dh, mu)
    f = ch.f(v, rho, mu)
    d_ch, d_box, d_noz = m.dyn(rho, v), m.dyn(rho, v_box), m.dyn(rho, v_noz)
    # [start: terms]
    terms = [
        ("pool -> upper box entry", fp["box_entry"] * d_noz),
        ("box -> plates contraction", ch.k_in * d_ch),
        ("friction in the channels", f * ch.L / ch.dh * d_ch),
        ("plates -> lower box expansion", ch.k_out * d_ch),
        ("lower box -> nozzle contraction", fp["nozzle_contraction"] * d_noz),
        ("nozzle friction", fp["nozzle_friction"] * d_noz),
        ("nozzle exit to the plenum", fp["nozzle_exit"] * d_noz),
    ]
    tot = sum(t for _, t in terms)
    # [end: terms]
    r = Report()
    r.line("WE 20-1: one standard assembly at its network flow")
    r.kv("element flow (m3/h)", q * 3600, ".3f")
    r.kv("velocities box / channel / nozzle (m/s)",
         f"{v_box:.3f} / {v:.3f} / {v_noz:.3f}")
    r.kv("dynamic pressures box/ch/noz (Pa)", f"{d_box:.0f} / {d_ch:.0f} / {d_noz:.0f}")
    r.kv("sigma plates, sigma nozzle", f"{base['sig_std']:.4f} / "
         f"{base['a_noz']/c.BOX_AREA:.4f}")
    r.kv("K_in, K_out (channel velocity)", f"{ch.k_in:.4f} / {ch.k_out:.4f}")
    r.kv("Re, f (Blasius)", f"{re:.0f} / {f:.5f}")
    r.kv("nozzle K: entry, contr, fric, exit",
         " ".join(f"{fp[k]:.4f}" for k in ("box_entry", "nozzle_contraction",
                                          "nozzle_friction", "nozzle_exit")))
    # nozzle friction factor: Blasius at the nominal element flow (as the
    # network uses it) against Colebrook (smooth) and the operating flow
    d_n = c.ch20("fittings")["nozzle_d_mm"] * 1e-3
    q_nom = base["q_tot"] / 25                    # as common.core: 40.07 m3/h
    re_nom = m.reynolds(rho, q_nom / base["a_noz"], d_n, mu)
    re_op = m.reynolds(rho, v_noz, d_n, mu)
    f_b = m.f_blasius(re_nom)
    r.kv("nozzle Re nominal / operating flow", f"{re_nom:.0f} / {re_op:.0f}")
    r.kv("nozzle f Blasius nom / op, Colebrook op",
         f"{f_b:.5f} / {m.f_blasius(re_op):.5f} / {m.f_colebrook(re_op)[0]:.5f}")
    r.kv("nozzle friction change, Colebrook op (Pa)",
         fp["nozzle_friction"] * d_noz * (m.f_colebrook(re_op)[0] / f_b - 1), ".1f")
    r.line()
    r.table(["term", "dp (Pa)", "share"], [[n, t, t / tot] for n, t in terms],
            ["", ".0f", ".4f"], widths=[32, 8, 7])
    r.kv("total irreversible loss (Pa)", tot, ".0f")
    r.kv("network core loss (Pa)", base["dp"], ".0f")
    plates = sum(t for n, t in terms if "plates" in n or "channels" in n)
    r.kv("share of the plate region", plates / tot, ".4f")
    r.kv("share of the end fittings", 1 - plates / tot, ".4f")
    r.kv("hydrostatic gain over the plates (Pa)", rho * m.G * ch.L, ".0f")
    r.save(OUT + "we1_dp.txt")
    # pressure along the path (piezometric, start 0 at the pool level)
    # s: static pressure at the same place = line - dynamic pressure there
    pts, p = [], 0.0
    pts.append([0, 0.0, 0.0])
    local = [d_box, d_ch, d_ch, d_box, d_noz, d_noz, 0.0]
    x = 0
    for (name, t), dyn in zip(terms, local):
        x += 1
        p -= t
        pts.append([x, p / 1e3, (p - dyn) / 1e3])
    write_csv("diagrams/data/ch20-chain.csv", ["step", "p", "s"], pts)


if __name__ == "__main__":
    losses()
    anl_check()
    we1()
