"""Chapter 20 extra examples: WE 20-8 (M) the ANL velocity series of the
same element family against the chapter's pressure-drop chain, WE 20-9
(N) the core network at reduced total flow (quasi-steady, for Ch 22) and
WE 20-10 (N) the effect of the friction law and inlet loss.

Output file names (we9_anl, we10_flow, we11_model) are historical: they
belong to WE 20-8, 20-9 and 20-10 respectively.

    python companion/ch20/lessons_extra.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report

OUT = "companion/ch20/expected/"


def anl_series():
    a = c.reg("hyd20.anl_th_10mw")
    rows = c.reg("hyd20.anl_th_rows")
    tw, W, L = a["channel_mm"] * 1e-3, a["channel_width_cm"] * 1e-2, a["Lc_cm"] * 1e-2
    rho, mu = a["rho"], a["mu"]
    de = 2 * tw / (1 + tw / W)
    sig = a["plates"] * tw / 8.0e-2                 # assumed Ac/Ao (U-192)
    # [start: anl]
    out = []
    for v, q, dp_pub in zip(rows["v_ms"], rows["q_elem_m3h"], rows["dp_bar"]):
        re = rho * v * de / mu
        k = a["K_in"] + m.f_blasius(re) * L / de + m.k_expansion(sig)
        dp = k * m.dyn(rho, v) / 1e5                   # bar
        q_c = 0.36 * a["plates"] * v * W * 100 * tw * 100
        out.append([v, re, q_c, q, dp, dp_pub, dp / dp_pub - 1])
    # [end: anl]
    r = Report()
    r.line("WE 20-8: ANL velocity series (TECDOC-233 Table A27), same chain")
    r.table(["v m/s", "Re", "Q calc", "Q pub", "dp bar", "pub", "diff"], out,
            [".2f", ".0f", ".2f", ".1f", ".4f", ".3f", "+.4f"])
    # exponent of the published series vs Blasius 1.75
    import math
    n_pub = math.log(rows["dp_bar"][-1] / rows["dp_bar"][0]) / math.log(rows["v_ms"][-1] / rows["v_ms"][0])
    n_cal = math.log(out[-1][4] / out[0][4]) / math.log(out[-1][0] / out[0][0])
    r.kv("exponent, published, end rows", n_pub, ".4f")
    r.kv("exponent, chain, end rows", n_cal, ".4f")
    # least-squares slope of ln dp on ln v over all four rows
    def ls(xs, ys):
        lx = [math.log(x) for x in xs]
        ly = [math.log(y) for y in ys]
        mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
        return (sum((a - mx) * (b - my) for a, b in zip(lx, ly))
                / sum((a - mx) ** 2 for a in lx))
    r.kv("exponent, published, 4-row fit", ls(rows["v_ms"], rows["dp_bar"]), ".4f")
    r.kv("exponent, chain, 4-row fit", ls([o[0] for o in out], [o[4] for o in out]), ".4f")
    r.save(OUT + "we9_anl.txt")


def reduced_flow():
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    paths = base["paths"]
    std, ctl = paths[0], paths[1]
    r = Report()
    r.line("WE 20-9: the core network at reduced total flow (quasi-steady)")
    rows = []
    for frac in (1.0, 0.8, 0.6, 0.4, 0.2, 0.15, 0.10, 0.07, 0.05):
        q = base["q_tot"] * frac
        dp, fl, _ = m.solve_network(paths, q, rho, mu)
        _, dpc = std.split(dp, rho, mu)
        ch = std.channels[0]
        v = ch.velocity(dpc, rho, mu)
        re = m.reynolds(rho, v, ch.dh, mu)
        _, dpc_c = ctl.split(dp, rho, mu)
        vc = ctl.channels[0].velocity(dpc_c, rho, mu)
        rows.append([frac, dp / 1e3, v, re, vc / v, sum(fl[2:]) / q])
    r.table(["flow", "dp kPa", "v std", "Re", "ctl/std", "bypass"], rows,
            [".2f", ".4f", ".4f", ".0f", ".4f", ".4f"])
    r.save(OUT + "we10_flow.txt")


def model_choice():
    """WE 20-10: how the friction law and the plate-inlet loss move the
    channel velocities and the core loss (same geometry)."""
    cases = [("Blasius, Weisbach (base)", dict()),
             ("Colebrook smooth", dict(model_f="colebrook")),
             ("laminar-equivalent D", dict(model_f="leq")),
             ("Blasius, K_in = 0.5", dict(k_in=0.5))]
    r = Report()
    r.line("WE 20-10: friction law and inlet loss vs the network results")
    rows = []
    for name, kw in cases:
        res = c.core(**kw)
        w = res["w"]
        v = res["std"].channels[0].velocity(res["dpc_std"], w["rho"], w["mu"])
        vc = res["ctl"].channels[0].velocity(res["dpc_ctl"], w["rho"], w["mu"])
        rows.append([name, res["dp"] / 1e3, v, vc, sum(res["flows"][2:]) / res["q_tot"]])
    r.table(["case", "dp kPa", "v std", "v ctl", "bypass"], rows,
            ["", ".3f", ".4f", ".4f", ".4f"], widths=[26, 7, 7, 7, 7])
    b0 = rows[0]
    for row in rows[1:]:
        r.kv(f"  {row[0]}: dp, v std change",
             f"{row[1]/b0[1]-1:+.4f} {row[2]/b0[2]-1:+.4f}")
    r.save(OUT + "we11_model.txt")


if __name__ == "__main__":
    anl_series()
    reduced_flow()
    model_choice()
