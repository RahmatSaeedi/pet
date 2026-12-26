"""Lessons sec-ch14-d-samarium (KEY d1) and sec-ch14-e-samarium: Pm-149 and
Sm-149 at equilibrium, the flux-independent worth, the approach after a
clean start, the rise after a shutdown and the burn-back after a restart.

Writes expected/l_samarium.txt and diagrams/data/ch14-sm.csv.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
from homayoun.report import Report, write_csv

import lib_de

PCM = lib_de.PCM
H = model.HOUR
DAY = model.DAY


# [start: solve]
def sm_equilibrium(sm: dict, f0: float, phi: float) -> dict:
    """Pm and Sm at equilibrium, the share of Pm that reaches Sm, and the
    worth with and without Pm burnout."""
    p_eq, s_eq = sm["sm"].equilibrium(f0, phi)
    reach = sm["lamP"] / (sm["lamP"] + sm["sP"] * phi)   # Pm -> Sm share
    rho_simple = -(sm["gP"] + sm["gS"]) / sm["nu"]
    rho = -sm["sS"] * s_eq * phi / (sm["nu"] * f0)
    return dict(p_eq=p_eq, s_eq=s_eq, reach=reach, rho_simple=rho_simple,
                rho=rho, ratio_inf=1.0 + p_eq / s_eq)
# [end: solve]


def main():
    sm = lib_de.sm_inputs("bol")
    f0 = lib_de.core_fission_density()
    phi = sm["phi"]
    e = sm_equilibrium(sm, f0, phi)
    r = Report()
    r.line("Samarium-149 chain (ENDF/B-VIII.0 yields, teaching sigma rule)")
    r.kv("Pm-149 half-life, lambda_P", f"{data.half_life('Pm-149', 'h'):.2f} h, "
         f"{sm['lamP']:.4e} 1/s")
    r.kv("mean life of Pm-149", 1 / sm["lamP"] / H, ".2f", "h")
    r.kv("gamma_Pm (cum), gamma_Sm (ind)", f"{sm['gP']:.5f}, {sm['gS']:.2e}")
    r.kv("sigma_S, sigma_P thermal group", f"{sm['sS'] / model.BARN:.4e}, "
         f"{sm['sP'] / model.BARN:.1f}", "", "b")
    r.kv("sigma_S phi at BOL", sm["sS"] * phi, ".4e", "1/s")
    r.kv("1/(sigma_S phi)", 1 / (sm["sS"] * phi) / DAY, ".3f", "d")
    r.kv("sigma_P phi / lambda_P", sm["sP"] * phi / sm["lamP"], ".4f")
    r.line()
    r.line("Equilibrium at the BOL core-average flux")
    r.kv("P_eq, S_eq", f"{e['p_eq']:.4e}, {e['s_eq']:.4e}", "", "1/cm3")
    r.kv("share of Pm reaching Sm", e["reach"], ".5f")
    r.kv("rho_Sm = -gamma/nu", e["rho_simple"] * PCM, ".1f", "pcm")
    r.kv("rho_Sm with Pm burnout", e["rho"] * PCM, ".1f", "pcm")
    r.kv("rho_Sm in dollars", e["rho"] / float(data.reg("hrr.beta_eff")), ".3f", "$")
    mix = lib_de.mixture(lib_de.anl_eol_split())
    bal = c.anl_balance_eol()["abs"]["Sm-149"]
    r.kv("EOL mixture gamma_Pm, nu", f"{mix['gP']:.5f}, {mix['nu']:.4f}")
    r.kv("EOL one-group share gamma/nu", mix["gP"] / mix["nu"], ".5f")
    r.kv("ANL EOL Sm share per produced", bal / c.anl_keff("eol"), ".5f")
    rows = []
    for ph in (1e13, 3e13, phi, 1e14, 2e14):
        ee = sm_equilibrium(sm, f0, ph)
        rows.append([ph, ee["rho"] * PCM, ee["ratio_inf"],
                     (ee["ratio_inf"] - 1) * ee["rho"] * PCM,
                     1 / (sm["sS"] * ph) / DAY])
    r.table(["phi", "rho_Sm pcm", "S_inf/S_eq", "extra pcm", "1/(sS phi) d"],
            rows, [".3e", ".1f", ".4f", ".1f", ".3f"])
    r.line("S_inf/S_eq: long after a shutdown from equilibrium")
    r.line()
    # clean start, shutdown, restart: one history at the BOL flux
    days = 40.0
    t1 = np.linspace(0, days * DAY, 4001)
    p1, s1 = sm["sm"].step(0.0, 0.0, f0, phi, t1)
    for fr in (0.5, 0.9, 0.99):
        tt = lib_de.first_crossing(t1, s1 / e["s_eq"], fr) / DAY
        r.kv(f"clean start: {100 * fr:.0f} % of S_eq", tt, ".2f", "d")
    t2 = np.linspace(0, 30 * DAY, 3001)
    p2, s2 = sm["sm"].step(e["p_eq"], e["s_eq"], 0.0, 0.0, t2)
    for fr in (0.5, 0.9):
        lev = 1 + fr * (e["ratio_inf"] - 1)
        tt = lib_de.first_crossing(t2, s2 / e["s_eq"], lev) / DAY
        r.kv(f"after shutdown: {100 * fr:.0f} % of the rise", tt, ".2f", "d")
    r.kv("closed form ln(1/(1-x))/lambda_P, x=0.9",
         np.log(10) / sm["lamP"] / DAY, ".2f", "d")
    # restart after 10 days of shutdown
    ps, ss = float(p2[1000]), float(s2[1000])               # 10 d
    t3 = np.linspace(0, 30 * DAY, 3001)
    p3, s3 = sm["sm"].step(ps, ss, f0, phi, t3)
    r.kv("restart after 10 d: S/S_eq at restart", ss / e["s_eq"], ".4f")
    i_min = int(np.argmin(s3))
    r.kv("  minimum S/S_eq after restart", s3[i_min] / e["s_eq"], ".4f")
    r.kv("  time of the minimum", t3[i_min] / DAY, ".2f", "d")
    r.kv("  S/S_eq 30 d after restart", s3[-1] / e["s_eq"], ".4f")
    r.save("companion/ch14/expected/l_samarium.txt")

    rows = [[t / DAY, s / e["s_eq"]] for t, s in zip(t1[::40], s1[::40])]
    rows += [[days + t / DAY, s / e["s_eq"]] for t, s in zip(t2[1:1001:10],
                                                           s2[1:1001:10])]
    rows += [[days + 10 + t / DAY, s / e["s_eq"]] for t, s in
             zip(t3[1::30], s3[1::30])]
    write_csv("diagrams/data/ch14-sm.csv", ["t", "s"], rows)


if __name__ == "__main__":
    main()
