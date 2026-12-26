"""WE 14-2 (A): the post-shutdown xenon peak of the HRR (BOL and EOL core
averages), by the closed form of lesson sec-ch14-e-shutdown, checked by the
exact solution; flux sensitivity (local flux factors next to the trap,
teaching values in the flux family A-274); comparison of the overshoot with
the ANL excess reactivity of the BOL and EOL cores (rods out) as a physics
comparison of two reactivities.

Writes expected/we2_peak.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import model
from homayoun.report import Report

import lib_de
import l_transients
from l_coreworth import W_CORE, state as core_state, window

PCM = lib_de.PCM
H = model.HOUR


# [start: solve]
def solve():
    out = {}
    for state in ("bol", "eol"):
        inp = lib_de.xe_inputs(state)
        r = inp["phi"] / inp["phiX"]
        q, tp, ratio = lib_de.xe_peak_closed(r, inp["lamI"], inp["lamX"],
                                             inp["gI"], inp["gX"])
        s = l_transients.shutdown(inp, inp["phi"])          # exact check
        rho_ex = model.rho(c.anl_keff(state))               # ANL, rods out
        allowed = 1.0 + rho_ex / (-s["rho_eq"])
        t_on, t_off = model.dead_time(s["i0"], s["x0"], inp["lamI"],
                                      inp["lamX"], allowed)
        out[state] = dict(inp=inp, r=r, q=q, tp=tp, ratio=ratio, s=s,
                          rho_ex=rho_ex, t_on=t_on, t_off=t_off)
    return out
# [end: solve]


def main():
    d = solve()
    r = Report()
    r.line("WE 14-2: xenon peak after a shutdown from equilibrium")
    for state in ("bol", "eol"):
        e = d[state]
        s = e["s"]
        r.line(f"{state.upper()}: phi = {e['inp']['phi']:.4e}, "
               f"r_X = {e['r']:.4f}")
        r.kv("  q = (gamma_I/gamma)(1 + r_X)", e["q"], ".4f")
        r.kv("  t_peak closed form, exact", f"{e['tp'] / H:.3f}, "
             f"{s['tp'] / H:.3f}", "", "h")
        r.kv("  X_max/X0 closed form, exact", f"{e['ratio']:.4f}, "
             f"{s['ratio']:.4f}")
        r.kv("  rho_X equilibrium", s["rho_eq"] * PCM, ".1f", "pcm")
        r.kv("  extra at the peak", s["extra"] * PCM, ".1f", "pcm")
        r.kv("  ANL excess (rods out)", e["rho_ex"] * PCM, ".1f", "pcm")
        if e["t_off"] > 0:
            r.kv("  overshoot > excess from, to", f"{e['t_on'] / H:.2f}, "
                 f"{e['t_off'] / H:.2f}", "", "h")
        else:
            r.line("  overshoot never exceeds the excess")
        cs = core_state(state)
        r.kv(f"  worth in the core ({W_CORE} x): eq., extra",
             f"{cs['worth'] * PCM:.0f}, {cs['worth'] * (cs['ratio'] - 1) * PCM:.0f}",
             "", "pcm")
        a, b = window(cs, e["rho_ex"])
        r.kv("  core worth > excess from, to", f"{a:.2f}, {b:.2f}", "", "h")
    r.line()
    inp = d["bol"]["inp"]
    r.line("Flux sensitivity (local flux = factor x BOL core average)")
    rows = []
    for fac in (0.5, 1.0, 1.5, 2.0, 2.5):
        phi = fac * inp["phi"]
        q, tp, ratio = lib_de.xe_peak_closed(phi / inp["phiX"], inp["lamI"],
                                             inp["lamX"], inp["gI"], inp["gX"])
        rho_eq = model.worth_equilibrium(inp["g"], inp["nu"], phi, inp["phiX"])
        rows.append([fac, phi / inp["phiX"], tp / H, ratio, rho_eq * PCM,
                     rho_eq * (ratio - 1) * PCM])
    r.table(["factor", "r", "t_peak h", "Xmax/X0", "rho_eq", "extra"], rows,
            [".1f", ".3f", ".2f", ".4f", ".1f", ".1f"])
    r.line("rho in pcm as if the whole core had that flux")
    r.save("companion/ch14/expected/we2_peak.txt")
    _ = np


if __name__ == "__main__":
    main()
