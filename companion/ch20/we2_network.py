"""WE 20-2 (N): flow split between standard and control assemblies and the
bypass paths of the HRR core network (lesson e-network).

    python companion/ch20/we2_network.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report

M3H = 3600.0


def velocities(res, which):
    w = res["w"]
    path = res[which]
    dpc = res["dpc_" + which]
    return [(ch.name, ch.velocity(dpc, w["rho"], w["mu"]), ch.n, ch.g)
            for ch in path.channels]


def report_case(r, res, title):
    w = res["w"]
    r.line(title)
    r.kv("core loss dp (kPa)", res["dp"] / 1e3, ".3f")
    r.kv("bisection steps", res["it"], "d")
    names = ["21 standard", "4 control", "trap orifice", "8 holes", "nozzle leaks"]
    q = res["flows"]
    for nm, qq in zip(names, q):
        r.kv(f"  {nm} (m3/h, share)", f"{qq*M3H:8.2f}  {qq/res['q_tot']:.4f}")
    byp = sum(q[2:])
    r.kv("total (m3/h)", sum(q) * M3H, ".2f")
    r.kv("bypass share", byp / res["q_tot"], ".4f")
    r.kv("flow per standard element (m3/h)", res["q_std"] * M3H, ".3f")
    r.kv("flow per control element (m3/h)", res["q_ctl"] * M3H, ".3f")
    r.kv("channel loss std / ctl (kPa)",
         f"{res['dpc_std']/1e3:.3f} / {res['dpc_ctl']/1e3:.3f}")
    for which in ("std", "ctl"):
        for nm, v, n, g in velocities(res, which):
            r.kv(f"  {which} {nm} x{n}, gap {g*1e3:.3f} mm (m/s)", v, ".4f")
    return byp


def solve():
    # [start: solve]
    base = c.core()                       # rods withdrawn, with bypass
    rods_in = c.core(rods="inserted")
    no_byp = c.core(with_bypass=False)
    # [end: solve]
    return base, rods_in, no_byp


if __name__ == "__main__":
    base, rods_in, no_byp = solve()
    r = Report()
    w = base["w"]
    r.line("WE 20-2: HRR core hydraulic network at 1000 m3/h (inlet density)")
    r.kv("property temperature (C)", w["T"], ".3f")
    r.kv("rho (kg/m3), mu (Pa s)", f"{w['rho']:.2f}  {w['mu']:.4e}")
    r.kv("volume flow at T (m3/h)", base["q_tot"] * M3H, ".2f")
    r.kv("fitting K on nozzle velocity", base["k_fit"], ".4f")
    r.line()
    report_case(r, base, "Case 1: blades withdrawn, bypass paths open")
    r.line()
    report_case(r, rods_in, "Case 2: blades inserted (slots split in two)")
    r.line()
    report_case(r, no_byp, "Case 3: blades withdrawn, no bypass")
    r.line()
    v_s = velocities(base, "std")[0][1]
    v_c = velocities(base, "ctl")[0][1]
    r.kv("ctl fuel / std inner velocity", v_c / v_s, ".4f")
    r.kv("std inner / 551-channel estimate", v_s / 3.3995, ".4f")
    r.save("companion/ch20/expected/we2_network.txt")
