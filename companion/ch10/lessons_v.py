"""Chapter 10 validation account (lesson i, WE 10-3, WE 10-11, section v).

ANL's Table 11 "core" average is over all regions containing fuel
(TECDOC-233 p. F-1.4), so the ANL trap/core ratios are trap/fuel ratios
like the model's. ANL's fluxes are for the BOL core (mixed burnup, map mean
24.2 %); the model ratio is computed for fresh fuel and for the uniform
EIR burnup rows that bracket the map mean, then interpolated linearly in
burnup to the map mean (a teaching estimate of the core-state effect).
Also: phi_th trap/core ratio from Chapter 6 (D-904) and the fresh-core k.

    lesson_v_state.txt
"""
from __future__ import annotations

import os

from common import data, fuel, hrr_solve, model, trap_radius_one_position
from homayoun.report import Report, ROOT


def ch06_values() -> dict:
    path = os.path.join(ROOT, "companion", "ch06", "expected",
                        "lesson_benchmark.txt")
    out = {}
    for line in open(path, encoding="utf-8"):
        if line.startswith("core: phi_th = n_th v0"):
            out["core_th"] = float(line.split()[-1])
        if line.startswith("trap: phi_th with f = "):
            out["trap_th"] = float(line.split()[-1])
    return out


# [start: state]
def state():
    rt = trap_radius_one_position()
    rows = {}
    for key, bu in (("bu0", 0.0), ("bu10", 9.94), ("bu29", 29.29)):
        _, m = hrr_solve(rt, fuel_mat=fuel(key))
        rows[key] = (bu, m["phi2_trap"] / m["phi2_fuel"],
                     m["phi2_centre"] / m["phi2_fuel"],
                     m["phi1_fuel"] / m["phi2_fuel"])
    mean = sum(data.reg("hrr.bol_burnup_map_pct")) / 25.0
    (b1, *v1), (b2, *v2) = rows["bu10"], rows["bu29"]
    w = (mean - b1) / (b2 - b1)
    interp = [a + w * (b - a) for a, b in zip(v1, v2)]
    bol = data.reg("hrr_anl.flux_leu_bol")
    anl = (bol[4] / bol[3], bol[5] / bol[3], bol[2] / bol[3])
    return rows, mean, interp, anl
# [end: state]


def main():
    rows, mean, interp, anl = state()
    r = Report()
    r.line("Trap/fuel ratios of the thermal group phi_2 (axial averages);")
    r.line("ANL 'core' = all regions containing fuel (TECDOC-233 p. F-1.4)")
    hdr = ["case", "trap avg", "centre", "phi_f/phi_2 fuel"]
    tab = [["model fresh (0 %)", *rows["bu0"][1:]],
           ["model uniform 9.94 %", *rows["bu10"][1:]],
           ["model uniform 29.29 %", *rows["bu29"][1:]],
           [f"model interp. {mean:.1f} %", *interp],
           ["ANL BOL (map mean 24.2 %)", *anl]]
    r.table(hdr, tab, ["s", ".4f", ".4f", ".4f"])
    r.line()
    r.line("model / ANL")
    r.table(["case", "trap avg", "centre", "phi_f/phi_2"],
            [["fresh model", *(rows["bu0"][i + 1] / anl[i] for i in range(3))],
             ["interpolated", *(interp[i] / anl[i] for i in range(3))]],
            ["s", ".4f", ".4f", ".4f"])
    r.line()
    c6 = ch06_values()
    bol = data.reg("hrr_anl.flux_leu_bol")
    r.line("D-904: trap/core for activation (phi_th, Chapter 6) vs phi_2")
    r.kv("ANL trap avg / core, phi_2", bol[4] / bol[3], ".4f")
    r.kv("ANL trap avg / core, phi_th", c6["trap_th"] / c6["core_th"], ".4f")
    r.kv("core phi_th / phi_2 (Chapter 6)", c6["core_th"] / bol[3], ".4f")
    r.kv("trap phi_th / phi_2 (Chapter 6)", c6["trap_th"] / bol[4], ".4f")
    r.line()
    k_model = hrr_solve(trap_radius_one_position())[1]["k"]
    k_anl = data.reg("hrr_anl.keff_leu_fresh")
    r.line("Fresh core k: model (1-D, trap) against ANL (x-y, fresh)")
    r.kv("10^5 (k_model - k_ANL)", 1e5 * (k_model - k_anl), "+.0f")
    r.kv("Delta rho = 1/k_ANL - 1/k_model (pcm)",
         1e5 * model.reactivity(k_model, k_anl), "+.0f")
    r.save("companion/ch10/expected/lesson_v_state.txt")


if __name__ == "__main__":
    main()
