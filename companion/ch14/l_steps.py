"""Hand steps that the lessons print (readability rewrite v5).

1. The least-squares sum of the k-infinity line, in five pairs.
2. The one-parameter model of the slope: eta and R against the table.
3. From a fresh core to the equilibrium cycle of a three-batch core.
4. Fissions per atom of Pu-239 against U-235 in the flux of a fresh element.
5. The step to half power, hour by hour; the peak after a shutdown from 1e14.
6. The mean of a curved function: saturation fraction in two halves of the fuel.
"""
from __future__ import annotations

import numpy as np

import common as c
import l_transients as lt
import lib_cfh as L
import lib_de
from common import data, model
from homayoun.report import Report


def run_in(b1: float, n: int = 3, cycles: int = 7) -> list[list[float]]:
    """Cycle burnup and discharge burnup from a fresh core, linear model."""
    core, rows = [0.0] * n, []
    for j in range(cycles):
        step = b1 - sum(core) / n            # every batch burns the same step
        core = sorted((b + step for b in core), reverse=True)
        rows.append([j + 1, step, core[0]] + core[:])
        core = [0.0] + core[1:]              # the oldest leaves, a fresh one
    return rows


def main() -> None:
    r = Report()
    tab = dict(zip(*c.kinf_table()))
    fit = L.kinf_fit(*data.reg("ch14.lrm_settings")["fit_range_pct"])
    r.line("Least-squares sum in pairs about 27.5 %")
    rows, tot = [], 0.0
    for d in (2.5, 7.5, 12.5, 17.5, 22.5):
        lo, hi = 27.5 - d, 27.5 + d
        dk = tab[hi] - tab[lo]
        rows.append([d, lo, hi, dk, d * dk])
        tot += d * dk
    r.table(["dist", "low %", "high %", "k(high)-k(low)", "product"], rows,
            [".1f", ".0f", ".0f", ".5f", ".4f"])
    r.line(f"sum {tot:.4f}; slope {tot / 2062.5:.6f} per %")
    r.line()

    eta = c.nu_u235() / 1.2005
    k5, k10 = tab[5], tab[10]
    kx = k5 + (k5 - k10)
    big_r = eta / kx - 1
    r.line("Slope model: only U-235 produces, the rest absorbs a constant amount")
    r.line(f"eta = nu/(1+alpha) = {eta:.4f}; k at 0 % with Xe, Sm {kx:.5f}; R = {big_r:.4f}")
    # Xe-135 and Sm-149 absorb per fission, so their part follows U-235
    xe, phi = c.xenon(), lib_de.sm_inputs("bol")["phi"]
    sat = xe.sx * phi / (xe.lx + xe.sx * phi)
    pois = (sum(c.xe_yields()) * sat + sum(c.sm_yields())) / 1.2005
    r.line(f"Xe + Sm absorptions per U-235 absorption {pois:.4f}; R without them {big_r - pois:.4f}")
    rows = []
    for lo, hi in ((5, 10), (25, 30), (45, 50)):
        m = (lo + hi) / 200
        mod = big_r / (eta * (1 - m) ** 2) * 1e5 / 100
        tb = 1e5 * (1 / tab[hi] - 1 / tab[lo]) / (hi - lo)
        rows.append([f"{lo}-{hi}", mod, mod * (1 - pois / big_r), tb])
    r.table(["B %", "all constant", "Xe, Sm with fissions", "table pcm/%"],
            rows, ["s", ".0f", ".0f", ".0f"])
    r.line()

    b1 = model.lrm_single_batch(fit["k0"], fit["a"], 0.69167)
    r.line(f"Run-in of a three-batch core, B1 = {b1:.2f} %")
    r.table(["cycle", "Bc %", "Bd %", "oldest", "middle", "youngest"],
            run_in(b1), [".0f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line()

    uf, pf = c.element_fission_rate() / c.element_n0()[0], 1.7525e-8
    r.line("Fissions per atom and second, fresh element at its power")
    r.line(f"U-235 {uf:.4e}, Pu-239 {pf:.4e} (l_chain.txt): ratio {pf / uf:.3f}")
    r.line()

    inp = lib_de.xe_inputs("bol")
    t, rho, rho0, rho1 = lt.step_power(inp, 1.0, 0.5)
    x = rho / rho0
    k = int(np.argmax(x))
    back = k + int(np.argmax(x[k:] <= 1.0))
    r.line("Step from full to half power: xenon over its full-power value")
    r.kv("maximum", x[k], ".3f", f"at {t[k] / 3600:.1f} h")
    r.kv("back to the old value at", t[back] / 3600, ".1f", "h")
    for h in (12, 24, 48):
        r.kv(f"value at {h} h", float(np.interp(h * 3600, t, x)), ".3f")
    r.kv("new equilibrium", rho1 / rho0, ".3f")
    r.line()

    rx = 1e14 / inp["phiX"]
    q, tp, peak = lib_de.xe_peak_closed(rx, inp["lamI"], inp["lamX"],
                                        inp["gI"], inp["gX"])
    r.line("Shutdown from a flux of 1e14")
    r.kv("r_X, q", f"{rx:.2f}, {q:.2f}")
    r.kv("kappa = q lam_X/(lam_I - lam_X)",
         q * inp["lamX"] / (inp["lamI"] - inp["lamX"]), ".1f")
    r.kv("peak", peak, ".2f", f"at {tp / 3600:.1f} h")
    r.line()

    r0 = inp["phi"] / inp["phiX"]
    lo, hi = [lib_de.saturation(a * r0) for a in (0.5, 1.5)]
    r.line("Saturation fraction: half the fuel at 0.5, half at 1.5 of the mean flux")
    r.line(f"{lo:.3f}, {hi:.3f}; mean {(lo + hi) / 2:.3f}; at the mean flux "
           f"{lib_de.saturation(r0):.3f}")
    r.save("companion/ch14/expected/l_steps.txt")


if __name__ == "__main__":
    main()
