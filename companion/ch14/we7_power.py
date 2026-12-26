"""WE 14-7 (N): xenon worth during a power manoeuvre (A-266: from
equilibrium at 100 % to 50 % for 8 h, then back to 100 %) and during a
start-up of a xenon-free core to full power, over 72 h, by the piecewise
exact solution (lesson sec-ch14-e-power), checked against a fine implicit
Euler integration.

Writes expected/we7_power.txt and diagrams/data/ch14-xe-power.csv.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import model
from homayoun.report import Report, write_csv

import lib_de

PCM = lib_de.PCM
H = model.HOUR


def implicit_euler(xe, phases, i0, x0, dt):
    """Backward Euler for the I-X equations, piecewise-constant power."""
    t, i, x = [0.0], [i0], [x0]
    for dur, f, phi in phases:
        n = int(round(dur / dt))
        a = xe.lp + xe.sp * phi
        mu = xe.lx + xe.sx * phi
        for _ in range(n):
            i_new = (i[-1] + dt * xe.gp * f) / (1 + dt * a)
            x_new = (x[-1] + dt * (xe.gx * f + xe.lp * i_new)) / (1 + dt * mu)
            i.append(i_new)
            x.append(x_new)
            t.append(t[-1] + dt)
    return np.array(t), np.array(x)


# [start: solve]
def solve():
    inp = lib_de.xe_inputs("bol")
    pm = c.reg14("power_manoeuvre")
    xe, f0, phi0 = inp["xe"], lib_de.core_fission_density(), inp["phi"]
    lo, t_lo, t_end = pm["low_fraction"], pm["low_h"] * H, pm["horizon_h"] * H
    i0, x0 = xe.equilibrium(f0, phi0)
    phases = [(t_lo, lo * f0, lo * phi0), (t_end - t_lo, f0, phi0)]
    t, _, x = xe.history(phases, i0, x0, n_per_phase=4000)
    rho = lib_de.rho_of_x(x, f0, phi0, inp["sx"], inp["nu"])
    tc, _, xc = xe.history([(t_end, f0, phi0)], 0.0, 0.0, n_per_phase=8000)
    rho_c = lib_de.rho_of_x(xc, f0, phi0, inp["sx"], inp["nu"])
    te, xe_eu = implicit_euler(xe, phases, i0, x0, 60.0)
    rho_eu = lib_de.rho_of_x(xe_eu, f0, phi0, inp["sx"], inp["nu"])
    return dict(inp=inp, pm=pm, t=t, rho=rho, tc=tc, rho_c=rho_c, te=te,
                rho_eu=rho_eu, rho0=float(rho[0]), t_lo=t_lo)
# [end: solve]


def main():
    d = solve()
    t, rho = d["t"], d["rho"]
    r = Report()
    r.line("WE 14-7: xenon worth in a power manoeuvre and a clean start-up")
    r.kv("low power, duration", f"{100 * d['pm']['low_fraction']:.0f} %, "
         f"{d['pm']['low_h']:.0f} h")
    r.kv("rho_X at 100 % equilibrium", d["rho0"] * PCM, ".1f", "pcm")
    k_lo = t <= d["t_lo"]
    i_min = int(np.argmin(rho[k_lo]))
    r.kv("most negative while at 50 %", f"{rho[k_lo][i_min] * PCM:.1f} pcm "
         f"at {t[k_lo][i_min] / H:.2f} h")
    r.kv("rho_X when power returns", float(np.interp(d["t_lo"], t, rho)) * PCM,
         ".1f", "pcm")
    k_hi = t > d["t_lo"]
    i_max = int(np.argmax(rho[k_hi]))
    r.kv("least negative after return", f"{rho[k_hi][i_max] * PCM:.1f} pcm "
         f"at {t[k_hi][i_max] / H:.2f} h")
    r.kv("swing (least - most negative)",
         (rho[k_hi][i_max] - rho[k_lo][i_min]) * PCM, ".1f", "pcm")
    r.kv("rho_X at 72 h", rho[-1] * PCM, ".1f", "pcm")
    for tt in (24.0, 48.0):
        r.kv(f"  difference from equilibrium at {tt:.0f} h",
             (float(np.interp(tt * H, t, rho)) - d["rho0"]) * PCM, ".1f", "pcm")
    dev = np.max(np.abs(np.interp(d["te"], t, rho) - d["rho_eu"])) * PCM
    r.kv("implicit Euler (60 s) max deviation", dev, ".2f", "pcm")
    r.line()
    r.line("Clean start-up to 100 % (xenon-free core)")
    tc, rc = d["tc"], d["rho_c"]
    for hh in (1, 4, 8, 12, 24, 36, 48, 72):
        r.kv(f"  rho_X after {hh} h", float(np.interp(hh * H, tc, rc)) * PCM,
             ".1f", "pcm")
    slope = float(np.interp(1 * H, tc, rc) - np.interp(0, tc, rc)) * PCM
    r.kv("  first-hour change", slope, ".1f", "pcm")
    r.save("companion/ch14/expected/we7_power.txt")

    rows = []
    for tt in np.linspace(0, d["pm"]["horizon_h"] * H, 289):
        rows.append([tt / H, -float(np.interp(tt, t, rho)) * PCM,
                     -float(np.interp(tt, tc, rc)) * PCM])
    write_csv("diagrams/data/ch14-xe-power.csv", ["t", "man", "start"], rows)


if __name__ == "__main__":
    main()
