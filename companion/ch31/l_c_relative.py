"""Lessons c-relative and c-counting: the relative (comparator) method of
neutron activation analysis, with a synthetic measurement (tag M).

A sample (0.200 g, true Mn content set in the register) and a Mn standard are
irradiated for 300 s in the pneumatic position (Chapter 26 position), decay
for different times and are counted for 600 s. Counts are generated from the
forward activation model with Poisson noise and a fixed seed, then analysed
by the relative method WITHOUT knowing the flux gradient, so the effect of the
gradient on the answer is the lesson. Output: expected/l_c_relative.txt
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, data, m


# [start: relative]
def relative_content(n_x, n_s, lam, t_irr, dec_x, dec_s, t_cnt, mass_x_g, mass_s_ug):
    """w_x = m_std (N_x/(S D C)_x) / (N_std/(S D C)_std) / m_sample, in ug/g."""
    fx = m.sdc(lam, t_irr, dec_x, t_cnt)
    fs = m.sdc(lam, t_irr, dec_s, t_cnt)
    ax = n_x / (fx["S"] * fx["D"] * fx["C"])
    as_ = n_s / (fs["S"] * fs["D"] * fs["C"])
    return mass_s_ug * (ax / as_) / mass_x_g
# [end: relative]


def scenario():
    r = c.reg("naa_relative")
    pos = c.position(r["position"])
    a = c.analyte("Mn-56")
    n_per_ug = data.constant("NA_per_mol") / a["M"] * 1e-6
    rate = m.hogdahl_rate(a["s0"], a["i0"], pos["phi_th"], pos["f"])
    return r, pos, a, n_per_ug, rate


def expected_counts():
    r, pos, a, n_per_ug, rate = scenario()
    args = (a["lam"], a["gam"], r["eff_peak"], r["t_irr_s"])
    n_std = m.counts(r["std_mn_ug"] * n_per_ug, rate, a["lam"], a["gam"],
                     r["eff_peak"], r["t_irr_s"], r["decay_std_s"], r["t_count_s"])
    mass_mn = r["true_mn_ug_per_g"] * r["mass_g"]
    n_x = m.counts(mass_mn * n_per_ug, rate * r["flux_ratio_sample_over_std"],
                   a["lam"], a["gam"], r["eff_peak"], r["t_irr_s"],
                   r["decay_sample_s"], r["t_count_s"])
    return n_x, n_std


def measured():
    r = c.reg("naa_relative")
    n_x, n_std = expected_counts()
    rng = np.random.default_rng(int(r["seed"]))
    return int(rng.poisson(n_x)), int(rng.poisson(n_std))


def main():
    r, pos, a, n_per_ug, rate = scenario()
    lam = a["lam"]
    rep = Report()
    rep.line("Relative NAA, Mn-56 (846.8 keV), synthetic measurement")
    rep.line(f"position pneumatic_tube: phi_th {pos['phi_th']:.3e}, f {pos['f']:g}")
    rep.kv("lambda Mn-56 (1/s)", lam, ".5e")
    rep.kv("Q0 = I0/sigma0 (Mn-55)", m.q0_of(a["s0"], a["i0"]), ".4f")
    rep.kv("1 + Q0/f", 1 + m.q0_of(a["s0"], a["i0"]) / pos["f"], ".5f")
    rep.kv("rate per Mn-55 atom (1/s)", rate, ".4e")
    rep.kv("Mn atoms per ug", n_per_ug, ".4e")
    rep.line()
    rows = []
    for nm, dec in (("sample", r["decay_sample_s"]), ("standard", r["decay_std_s"])):
        f = m.sdc(lam, r["t_irr_s"], dec, r["t_count_s"])
        rows.append([nm, dec, f["S"], f["D"], f["C"], f["S"] * f["D"] * f["C"]])
    rep.table(["", "t_decay s", "S", "D", "C", "S D C"], rows,
              ["s", ".0f", ".6f", ".5f", ".6f", ".6e"])
    n_x, n_std = expected_counts()
    rep.line()
    rep.kv("expected net counts, standard", n_std, ".1f")
    rep.kv("expected net counts, sample", n_x, ".1f")
    cx, cs = measured()
    rep.kv("measured (Poisson, seed fixed) standard", cs, "d")
    rep.kv("measured (Poisson, seed fixed) sample", cx, "d")
    w = relative_content(cx, cs, lam, r["t_irr_s"], r["decay_sample_s"],
                         r["decay_std_s"], r["t_count_s"], r["mass_g"], r["std_mn_ug"])
    rep.kv("relative-method Mn content (ug/g)", w, ".2f")
    rep.kv("true content (ug/g)", r["true_mn_ug_per_g"], ".2f")
    rep.kv("estimate / true  (flux ratio 0.97 and noise)", w / r["true_mn_ug_per_g"], ".4f")
    w0 = relative_content(n_x, n_std, lam, r["t_irr_s"], r["decay_sample_s"],
                          r["decay_std_s"], r["t_count_s"], r["mass_g"], r["std_mn_ug"])
    rep.kv("noise-free estimate / true", w0 / r["true_mn_ug_per_g"], ".5f")
    rel = 1 / math.sqrt(cx) ** 2 + 1 / math.sqrt(cs) ** 2
    rep.kv("relative counting uncertainty 1 sd (quadrature)", math.sqrt(1 / cx + 1 / cs), ".5f")
    # what a wrong decay correction would do
    wbad = relative_content(cx, cs, lam, r["t_irr_s"], 0.0, 0.0, r["t_count_s"],
                            r["mass_g"], r["std_mn_ug"])
    rep.kv("estimate if decay times are ignored (ug/g)", wbad, ".2f")
    rep.kv("ratio of the two decay factors D_std/D_sample",
           math.exp(-lam * (r["decay_std_s"] - r["decay_sample_s"])), ".5f")
    # absolute activity at start of counting, for the reader's hand check
    rep.kv("A_std at start of counting (Bq, peak counting rate / eps gamma)",
           lam * (n_std / (r["eff_peak"] * a["gam"] * (1 - math.exp(-lam * r["t_count_s"])))), ".4e")
    rep.save("companion/ch31/expected/l_c_relative.txt")


if __name__ == "__main__":
    main()
