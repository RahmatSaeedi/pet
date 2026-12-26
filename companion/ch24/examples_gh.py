"""Chapter 24 worked examples on beryllium and steel: WE 24-3 (He-3 and
Li-6 after a long shutdown), WE 24-4 (Be block replacement planning),
WE 24-7 (helium in 304L near the trap). Builds on lessons_g / lessons_h.

    python companion/ch24/examples_gh.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, model, ds2_year, position_phi_th
import lessons_g as lg
import lessons_h as lh

SEC_A = lg.SEC_A


def we3() -> Report:
    _, o = lg.lesson_chain()
    h = R("ch24.be_histories")
    sl = o["sl"]
    f, be, a, t = sl["fuel"], sl["be"], sl["a"], sl["t"]
    k0 = sl["be_k"]
    g = R("ch24.phi_th_over_phi2_reflector")
    x = sl["be_x"]; rr = x > a
    w1 = float(np.trapezoid(sl["be_p1"][rr], x[rr]) / t) / o["p1"]

    def drho(he3, li6):
        dsa = (he3 * o["s_he"] + li6 * o["s_li"]) * 1e-24 * g * w1
        k1 = lg.M10.slab_k(f, lg.M10.with_extra_absorption(be, dsa), a, t)
        return (1 / k0 - 1 / k1) * 1e5, dsa

    r = Report()
    r.line("WE 24-3: He-3 and Li-6 in a Be reflector after a long shutdown")
    r.kv("outage length", h["outage_d"], "d", "d")
    rows = []
    slopes = []
    for yrs in h["years_at_power"]:
        ch = model.be_chain_operation(o["nb"], o["ra"] * o["cf"], o["r2"] * o["cf"],
                                      o["burn_li"] * o["cf"], o["burn_he"] * o["cf"],
                                      o["lam_t"], np.array([yrs * SEC_A]))
        li0, t0, he0 = ch["Li6"][0], ch["T"][0], ch["He3"][0]
        he1 = float(model.he3_after_shutdown(t0, he0, o["lam_t"], h["outage_d"] * 86400))
        r0, ds0 = drho(he0, li0)
        r1, ds1 = drho(he1, li0)
        rows.append([yrs, li0, t0, he0, he1, r0, r1 - r0])
        slopes.append((r1 - r0) / (ds1 - ds0))
    r.table(["years", "Li-6", "H-3", "He-3 stop", "He-3 end", "rho stop", "d rho out"], rows,
            ["d", ".2e", ".2e", ".2e", ".2e", ".0f", ".0f"])
    r.line("densities in 1/cm3; rho in pcm (model change vs clean Be, Ch 10 slab)")
    r.kv("lambda_T x outage", o["lam_t"] * h["outage_d"] * 86400, ".5f")
    r.kv("Li-6 time constant at power", 1 / (o["burn_li"] * o["cf"]) / 86400, ".0f", "d")
    r.kv("model slope d rho / d Sigma_a2 (10 a)", slopes[-1] / 1e3, ".2f", "pcm per 1e-3/cm")
    return r


def we4() -> Report:
    _, o = lg.lesson_chain()
    sl = o["sl"]
    rx = o["rx"]
    y = ds2_year()
    lim = R("ch24.be_fluence_illustrative")
    c = R("ch24.be_replacement_costs")
    shares = R("ch24.be_spectrum_share")
    per_s = y["fpd_per_year"] * 86400
    depths = (0.0, 3.85, 7.7)
    p = [lg.at(sl, "be", d)[0] for d in depths]
    fl_front = rx["phi_gt1"] * p[0] * per_s        # E > 1 MeV, per year, share 1
    r = Report()
    r.line("WE 24-4: Be block replacement planning (illustrative fluence)")
    r.kv("illustrative planning fluence", lim, ".2e", "n/cm2 (E > 1 MeV)")
    r.kv("front-face fluence per CDR year", fl_front, ".3e", "n/cm2")
    r.kv("relative fast flux of three rows", " / ".join(f"{v:.3f}" for v in p))
    life_a = lim / fl_front
    p_mean = sum(p) / 3
    life_rot = lim / (rx["phi_gt1"] * p_mean * per_s)
    r.kv("A: front-row life, no row swap", life_a, ".1f", "a")
    r.kv("B: life with row swap (mean)", life_rot, ".1f", "a")
    r.line("  B is an idealised limit: every block sees the three-row mean,")
    r.line("  which only many swaps approach; one swap is modelled below (C)")
    # C: one swap at time t: front and back rows exchange, the middle stays.
    # A block's fluence, in years of front-row exposure, must stay below
    # lim / fl_front; the set's life is the first block to reach it.
    budget = life_a * p[0]                 # lim / (rx phi_gt1 per_s), share 1

    def swap_life(t: float, s: float) -> float:
        b = budget / s
        t1 = b / p[0] if p[0] * t >= b else t + (b - p[0] * t) / p[2]   # starts in front
        t2 = b / p[2] if p[2] * t >= b else t + (b - p[2] * t) / p[0]   # starts at the back
        return min(t1, t2, b / p[1])

    t_best = budget * (1 / p[2] - 1 / p[0]) / ((p[0] / p[2] - 1) + (1 - p[2] / p[0]))
    t_fix = life_a / 2.0                    # half the front row's life
    r.kv("C: one swap at half the front-row life", t_fix, ".1f", "a")
    r.kv("C: life with that swap", swap_life(t_fix, 1.0), ".1f", "a")
    r.kv("C: best single swap year", t_best, ".1f", "a")
    r.kv("C: life with the best single swap", swap_life(t_best, 1.0), ".1f", "a")
    r.kv("C: middle-row life (never swapped)", budget / p[1], ".1f", "a")
    i = c["discount_rate"]; hz = c["horizon_a"]
    r.kv("C: best-swap life beyond the horizon", swap_life(t_best, 1.0) - hz, ".1f", "a")

    def pv(cost: float, t: float) -> float:
        return cost / (1 + i) ** t if t < hz else 0.0

    rows = []
    for s in shares:
        la, lb = life_a / s, life_rot / s
        pv_all = pv(c["full_set"] + c["outage_cost"], la)
        pv_front = pv(c["front_row"] + c["outage_cost"], la)
        row = [s, la, lb, pv_all, pv_front]
        for t in (t_fix / s, t_best / s):
            if la >= hz:                     # nothing reaches the fluence: no swap
                row.append(0.0)
                continue
            # the swap, then one row replaced when the first block reaches it
            row.append(pv(c["rotation"] + c["outage_cost"], t)
                       + pv(c["front_row"] + c["outage_cost"], swap_life(t, s)))
        rows.append(row)
    r.table(["share", "life A a", "life B a", "PV all", "PV front",
             "PV swap half", "PV swap best"], rows,
            [".1f", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line(f"present values in relative units, rate {i:.2f}, horizon {hz} a;")
    r.line("0 = no cost inside the horizon; methods compared, no plan chosen")
    rep = R("materials24.be_replacement_reported")
    r.kv("reported only: Petten / BR2", f"{rep['petten_n_cm2']:.1e} / {rep['br2_n_cm2']:.1e} n/cm2")
    return r


def we7() -> Report:
    ni = R("materials24.ni_thermal")
    comp = R("ch24.steel_nominal")
    frac, w = lh.steel_atoms(comp)
    from common import nuc
    x58 = frac["Ni"] * nuc()["abundance"]["Ni-58"]["value"] / 100.0
    s58, s59a = ni["Ni58_g"], ni["Ni59_a"]
    s59 = ni["Ni59_g"] + ni["Ni59_a"] + ni["Ni59_p"]
    y = ds2_year()
    per_s = y["fpd_per_year"] * 86400
    r = Report()
    r.line("WE 24-7: helium in 304L near the trap: years to 1, 10, 100 appm")
    rows = []
    for name, phi in zip(R("spectra06.positions")[:3], position_phi_th()[:3]):  # Ch 10 trap/in-core
        out = [name]
        for target in (1.0, 10.0, 100.0):
            fn = lambda tt: float(model.ni_two_step_he(s58, s59, s59a, phi, np.array([tt]))[0]) * x58 * 1e6 - target
            lo, hi = 1.0, 200 * per_s
            for _ in range(80):
                mid = math.sqrt(lo * hi)
                if fn(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            out.append(hi / per_s)
        # small-fluence estimate for 1 appm: Phi = sqrt(2 x 1e-6 / (x58 s58 s59a)) / 1e-24
        fl1 = math.sqrt(2e-6 / (x58 * s58 * s59a)) / 1e-24
        out.append(fl1 / phi / per_s)
        rows.append(out)
    r.table(["position", "a to 1", "a to 10", "a to 100", "quad a to 1"], rows,
            ["", ".3f", ".2f", ".1f", ".3f"])
    r.kv("Ni-58 atom fraction in 304L", x58, ".4f")
    return r


if __name__ == "__main__":
    we3().save("companion/ch24/expected/we3_be_poison.txt")
    we4().save("companion/ch24/expected/we4_be_replace.txt")
    we7().save("companion/ch24/expected/we7_helium.txt")
