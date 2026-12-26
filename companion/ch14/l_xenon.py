"""Lesson sec-ch14-d-xenon (KEY d1): iodine and xenon at equilibrium, the
xenon flux phi_X, the one-group equilibrium worth, its two limits, the flux
scan for the figure, and the approach to equilibrium after a clean start.

Writes expected/l_xenon.txt and diagrams/data/ch14-xe-eq.csv.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import model
from homayoun.report import Report, write_csv

import lib_de

PCM = lib_de.PCM
H = model.HOUR
BETA = float(c.data.reg("hrr.beta_eff"))


# [start: solve]
def equilibrium(phi: float, inp: dict) -> dict:
    """Equilibrium iodine and xenon densities (per cm3) in the core-average
    fuel region at 10 MW, the burnout share and the one-group worth."""
    f0 = lib_de.core_fission_density()             # fissions / (cm3 s)
    i_eq, x_eq = inp["xe"].equilibrium(f0, phi)
    burn = inp["sx"] * phi                          # 1/s per xenon atom
    r = phi / inp["phiX"]
    rho = model.worth_equilibrium(inp["g"], inp["nu"], phi, inp["phiX"])
    return dict(f0=f0, i_eq=i_eq, x_eq=x_eq, burn=burn, r=r,
                share=burn / (burn + inp["lamX"]), rho=rho)
# [end: solve]


def approach(inp: dict, phi: float, hours: float = 120.0) -> dict:
    """Xenon after a clean start at full power: times to 50/90/99 % of the
    equilibrium worth (exact two-member solution)."""
    t = np.linspace(0.0, hours * H, 24001)
    f0 = lib_de.core_fission_density()
    _, x = inp["xe"].step(0.0, 0.0, f0, phi, t)
    _, x_eq = inp["xe"].equilibrium(f0, phi)
    out = {}
    for fr in (0.5, 0.9, 0.99):
        out[fr] = lib_de.first_crossing(t, x / x_eq, fr) / H
    return out


def main():
    inp = lib_de.xe_inputs("bol")
    eol = lib_de.xe_inputs("eol")
    sig_b = inp["sx"] / model.BARN
    r = Report()
    r.line("Xenon-135 chain constants (ENDF/B-VIII.0 yields, teaching sigma rule)")
    r.kv("lambda_I, lambda_X", f"{inp['lamI']:.4e}, {inp['lamX']:.4e}", "", "1/s")
    r.kv("gamma_I, gamma_X, gamma", f"{inp['gI']:.5f}, {inp['gX']:.5f}, "
         f"{inp['g']:.5f}")
    r.kv("sigma_X thermal group", sig_b, ".4e", "b")
    r.kv("sigma_I thermal group", inp["sI"] / model.BARN, ".2f", "b")
    r.kv("nu-bar U-235", inp["nu"], ".4f")
    r.kv("phi_X = lambda_X/sigma_X", inp["phiX"], ".4e", "n/(cm2 s)")
    r.kv("saturation limit gamma/nu", -inp["g"] / inp["nu"] * PCM, ".1f", "pcm")
    epi = c.sigma_epi("Xe-135") * model.BARN * c.anl_flux("bol")[1]
    r.kv("epithermal burnout (ANL group 2)", epi, ".3e", "1/s")
    r.line()
    r.line("Core-average fuel region at 10 MW")
    r.kv("fuelled volume (25 positions)", lib_de.core_volume_cm3(), ".1f", "cm3")
    for name, d in (("BOL", inp), ("EOL", eol)):
        e = equilibrium(d["phi"], d)
        r.line(f"{name}: phi = {d['phi']:.4e} n/(cm2 s)")
        r.kv("  fission density", e["f0"], ".4e", "1/(cm3 s)")
        r.kv("  I_eq, X_eq", f"{e['i_eq']:.4e}, {e['x_eq']:.4e}", "", "1/cm3")
        r.kv("  I_eq / X_eq", e["i_eq"] / e["x_eq"], ".4f")
        r.kv("  sigma_X phi (burnout rate)", e["burn"], ".4e", "1/s")
        r.kv("  r_X = phi/phi_X", e["r"], ".4f")
        r.kv("  share of xenon lost by burnout", e["share"], ".4f")
        r.kv("  rho_X (one group)", e["rho"] * PCM, ".1f", "pcm")
        r.kv("  rho_X in dollars (ANL beta)", e["rho"] / BETA, ".3f", "$")
    r.line()
    r.line("Worth against flux (one group, U-235 yields)")
    rows = []
    for phi in (1e12, 3e12, 1e13, inp["phiX"], 3e13, inp["phi"], 1e14,
                3e14, 1e15):
        rho = model.worth_equilibrium(inp["g"], inp["nu"], phi, inp["phiX"])
        rows.append([phi, phi / inp["phiX"], rho * PCM,
                     rho / (-inp["g"] / inp["nu"])])
    r.table(["phi", "phi/phi_X", "rho_X pcm", "of limit"], rows,
            [".3e", ".4f", ".1f", ".4f"])
    lo = -inp["g"] / inp["nu"] * 1e12 / inp["phiX"] * PCM
    r.kv("low-flux line at 1e12: -(g/nu) phi/phi_X", lo, ".1f", "pcm")
    r.line()
    a = approach(inp, inp["phi"])
    r.line("Clean start at full power (BOL flux): xenon reaches")
    for fr, t in a.items():
        r.kv(f"  {100 * fr:.0f} % of equilibrium", t, ".2f", "h")
    r.save("companion/ch14/expected/l_xenon.txt")

    phis = np.logspace(11, 15, 81)
    rho = [model.worth_equilibrium(inp["g"], inp["nu"], p, inp["phiX"]) * PCM
           for p in phis]
    write_csv("diagrams/data/ch14-xe-eq.csv", ["phi", "rho", "lim"],
              [[p, -x, inp["g"] / inp["nu"] * PCM] for p, x in zip(phis, rho)])


if __name__ == "__main__":
    main()
