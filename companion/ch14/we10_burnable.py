"""WE 14-10 (A/N): which burnable absorber flattens the reactivity of one
HRR cycle? The core without absorber follows the ANL cycle: rho_BOL
(keff 1.02127) falling linearly to rho_EOL (keff 1.00142) over the cycle
length of the writer's l_units (5 % step, 40.14 FPD). Added: B-10 spread
thinly or a Gd-157 black layer (A-272), both -1500 pcm at BOL; plus the
Gd layer with the areal density whose black burn-through equals the cycle.
Reports the excess at BOL and EOL, the swing and the residual penalty.
Writes expected/we10_burnable.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
import l_burnable as lb
import l_burnup
from homayoun.report import Report

DAY = model.DAY


# [start: solve]
def cycle_with_absorber():
    s = lb.inputs()
    ba = data.reg("ch14.burnable_absorber")
    rho_b = model.rho(c.anl_keff("bol"))
    rho_e = model.rho(c.anl_keff("eol"))
    step = data.reg("hrr_cycle14.burnup_step_pct") / 100.0
    g_mwd = l_burnup.energy_inputs()["g_bal"]                # g/MWd
    t_c = step * c.m235_core() / g_mwd / data.reg("hrr.power")  # FPD
    slope = (rho_b - rho_e) / t_c                          # per day
    t = np.linspace(0.0, t_c, 401)
    base = rho_b - slope * t
    rho0 = ba["rho0_pcm"] * 1e-5
    sig = s["s_gd"] * model.BARN
    n_match = 0.5 * s["phi"] * t_c * DAY            # black burn-through = T_c
    cases = {"none": base,
             "B-10 thin": base + model.ba_homogeneous(rho0, s["rate_b10"],
                                                      t * DAY)}
    for name, n0 in (("Gd layer (register)", ba["gd157_areal_cm2"]),
                     ("Gd layer (matched)", n_match)):
        ts, _, ratio = lb.layer_history(n0, sig, s["phi"], t_c * DAY * 1.2,
                                        0.05 * DAY)
        cases[name] = base + rho0 * np.interp(t * DAY, ts, ratio)
    return dict(t=t, t_c=t_c, slope=slope, rho_b=rho_b, rho_e=rho_e,
                cases=cases, n_match=n_match, rate=s["rate_b10"])
# [end: solve]


def main():
    s = cycle_with_absorber()
    r = Report()
    r.line("One HRR cycle with and without a burnable absorber")
    r.kv("cycle length (5 % step)", s["t_c"], ".2f", "FPD")
    r.kv("rho BOL, EOL (ANL, rods out)",
         f"{1e5 * s['rho_b']:.0f}, {1e5 * s['rho_e']:.0f}", "", "pcm")
    r.kv("slope of the cycle", 1e5 * s["slope"], ".2f", "pcm/FPD")
    r.kv("B-10 fraction left at EOL", float(np.exp(-s["rate"] * s["t_c"] *
                                                   DAY)), ".4f")
    r.kv("Gd areal density for burn-through = T_c", s["n_match"], ".3e",
         "1/cm2")
    rows = []
    base = s["cases"]["none"]
    for name, rho in s["cases"].items():
        k = int(np.argmin(rho))
        rows.append([name, 1e5 * rho[0], 1e5 * rho[-1], 1e5 * rho.min(),
                     s["t"][k], 1e5 * (rho.max() - rho.min()),
                     1e5 * (rho[-1] - base[-1])])
    r.table(["absorber", "BOL", "EOL", "min", "at FPD", "swing", "EOL pen."],
            rows, ["s", ".0f", ".0f", ".0f", ".1f", ".0f", ".0f"])
    r.line("(pcm; EOL pen. = residual worth still in the core at EOL)")
    r.line()
    r.line("Largest BOL worth that keeps the rods-out excess >= 0")
    rho0 = data.reg("ch14.burnable_absorber")["rho0_pcm"] * 1e-5
    rows = []
    for name, rho in s["cases"].items():
        if name == "none":
            continue
        shape = (rho - base) / rho0                 # worth / BOL worth
        ok = shape > 1e-6
        r_star = -float(np.min(base[ok] / shape[ok]))
        new = base + r_star * shape
        k = int(np.argmin(new))
        rows.append([name, 1e5 * r_star, 1e5 * new[0], 1e5 * new[-1],
                     s["t"][k], 1e5 * (new.max() - new.min())])
    r.table(["absorber", "worth", "BOL", "EOL", "min at", "swing"], rows,
            ["s", ".0f", ".0f", ".0f", ".1f", ".0f"])
    r.line("(pcm; the absorber shape of each row kept, worth scaled)")
    r.save("companion/ch14/expected/we10_burnable.txt")


if __name__ == "__main__":
    main()
