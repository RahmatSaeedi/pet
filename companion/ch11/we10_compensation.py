"""WE 11-10 (M): measuring a sample worth by rod compensation; the
uncertainty budget.

Synthetic data (A-212): one control rod of the HRR model (single-rod exact
worth from WE 11-6) holds the core critical at a depth z1; the sample
(the Te target of WE 11-3 with the displacement of its capsule, WE 11-8)
is loaded and the rod moves to z2. 'True' positions come from the exact
axial S-curve (lesson l_scurve); readings carry Gaussian noise. The
analyst converts positions to reactivity with the sin^2 law and the rod
worth, and propagates three uncertainties.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import R, model
from homayoun.report import Report
from l_scurve import solve as scurve_solve
from we3_targets import solve as targets_solve
from we6_rods import solve as rods_solve
from we8_displacement import solve as disp_solve


# [start: solve]
def solve():
    c = R("ch11.compensation")
    _, _, Ht, _, rows, full = scurve_solve()
    zs = np.array([z for z, _, _ in rows])
    fr = np.array([e / full for _, e, _ in rows])
    true_frac = lambda z: float(np.interp(z, zs, fr))
    W = abs(rods_solve()[5][0][2])                   # one rod, exact (WE 11-6)
    te = targets_solve()[2][2][5]                     # Te target absorption
    cap = disp_solve()[5]["exact"]                    # capsule displacement
    sample = te + cap                                 # net worth
    z1 = c["depth_cm"]
    # the rod withdraws: F(z2) = F(z1) + sample / W
    z2 = brentq(lambda z: true_frac(z) - (true_frac(z1) + sample / W), 0, Ht)
    rng = np.random.default_rng(c["seed"])
    s = c["sigma_read_mm"] / 10.0
    r1 = z1 + rng.normal(0, s, c["n_read"])
    r2 = z2 + rng.normal(0, s, c["n_read"])
    m1, m2 = r1.mean(), r2.mean()
    law = lambda z: model.rod_integral_fraction(z, Ht)
    meas = W * (law(m2) - law(m1))
    # uncertainty budget (1 sigma)
    sz = s / math.sqrt(c["n_read"])
    slope = W * model.rod_differential_fraction(0.5 * (m1 + m2), Ht)
    u_pos = slope * math.sqrt(2) * sz
    u_worth = abs(meas) * c["rod_worth_rel_unc"]
    u_shape = abs(W * (true_frac(m2) - true_frac(m1)) - meas)
    u_tot = math.sqrt(u_pos ** 2 + u_worth ** 2 + u_shape ** 2)
    return dict(W=W, te=te, cap=cap, sample=sample, z1=z1, z2=z2, m1=m1, m2=m2,
                meas=meas, slope=slope, u_pos=u_pos, u_worth=u_worth,
                u_shape=u_shape, u_tot=u_tot, Ht=Ht)
# [end: solve]


def main():
    d = solve()
    r = Report()
    r.kv("worth of the compensating rod", d["W"], ".5f")
    r.kv("Te target absorption", model.pcm(d["te"]), ".2f", "pcm")
    r.kv("capsule displacement", model.pcm(d["cap"]), ".2f", "pcm")
    r.kv("net sample worth (truth)", model.pcm(d["sample"]), ".2f", "pcm")
    r.kv("true rod depths z1, z2", f"{d['z1']:.3f}, {d['z2']:.3f}", "", "cm")
    r.kv("mean readings z1, z2", f"{d['m1']:.3f}, {d['m2']:.3f}", "", "cm")
    r.kv("differential worth near z", model.pcm(d["slope"]), ".1f", "pcm/cm")
    r.kv("measured worth (sin^2 law)", model.pcm(d["meas"]), ".2f", "pcm")
    r.line()
    r.table(["uncertainty (1 sigma)", "pcm"],
            [["position readings", model.pcm(d["u_pos"])],
             ["rod total worth", model.pcm(d["u_worth"])],
             ["S-curve shape (sin^2 vs exact)", model.pcm(d["u_shape"])],
             ["combined", model.pcm(d["u_tot"])]], ["s", ".2f"])
    r.kv("|measured| / combined sigma", abs(d["meas"]) / d["u_tot"], ".2f")
    r.save("companion/ch11/expected/we10_compensation.txt")


if __name__ == "__main__":
    main()
