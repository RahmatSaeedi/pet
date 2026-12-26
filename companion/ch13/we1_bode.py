"""WE 13-1 (N): Bode plot of the zero-power transfer function of the HRR.

Magnitude |G0| beta (per dollar) and phase from 1e-4 to 1e3 Hz for the ANL
six-family set of the LEU core; the same with the ENDF/B-VIII.0 U-235
abundances and decay constants scaled to the same beta_eff (Ch 12 overlay);
the corner frequencies and the -3 dB point found numerically.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, kin, model
from homayoun.report import Report, write_csv


def endf_set(k):
    d = data.nuclear()["neutron_xs"]["fission"]["U-235"]["delayed_endf8"]
    a = np.array(d["a"]["value"], float)
    return model.make_kin(a / a.sum() * k.beta, d["lambda"]["value"], k.Lam)


# [start: solve]
def solve():
    k = kin()
    ke = endf_set(k)
    f = np.logspace(-4, 3, 141)                  # Hz
    m6, p6 = model.bode(lambda s: model.G0(s, k), f)
    me, pe = model.bode(lambda s: model.G0(s, ke), f)
    m6, me = m6 * k.beta, me * ke.beta           # per dollar
    # -3 dB above the plateau: |G0| beta = 1/sqrt(2) on the high side
    g = lambda x: abs(model.G0(2j * math.pi * x, k)) * k.beta - 2 ** -0.5
    f3 = model.critical_value(g, 1.0, 1e3)
    # plateau: frequency band where |G0| beta is within 5 % of 1
    band = f[np.abs(m6 - 1.0) < 0.05]
    return k, f, m6, p6, me, pe, f3, band
# [end: solve]


def main():
    k, f, m6, p6, me, pe, f3, band = solve()
    rep = Report()
    rep.line("Bode data of G0 for the HRR LEU core (|G0| beta, per dollar)")
    idx = [int(np.argmin(abs(f - x))) for x in
           (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 26.47, 100.0, 1e3)]
    rep.table(["f Hz", "|G0|b ANL", "dB", "phase ANL", "|G0|b ENDF8",
               "phase ENDF8"],
              [[f[i], m6[i], 20 * math.log10(m6[i]), p6[i], me[i], pe[i]]
               for i in idx], [".3g", ".4g", ".2f", ".2f", ".4g", ".2f"])
    rep.line()
    rep.kv("-3 dB frequency (high side)", f3, ".3f", "Hz")
    rep.kv("  beta/(2 pi Lambda)", k.beta / (2 * math.pi * k.Lam), ".3f", "Hz")
    rep.kv("plateau within 5 %: from", band.min(), ".3g", "Hz")
    rep.kv("                    to", band.max(), ".3g", "Hz")
    rep.kv("largest |ENDF8/ANL - 1|", float(np.max(np.abs(me / m6 - 1))), ".4f")
    rep.kv("  at frequency", float(f[np.argmax(np.abs(me / m6 - 1))]), ".3g", "Hz")
    rep.kv("largest phase difference", float(np.max(np.abs(pe - p6))), ".2f", "deg")
    rep.save("companion/ch13/expected/we1_bode.txt")
    write_csv("diagrams/data/ch13-bode.csv", ["f", "m6", "p6", "me", "pe"],
              [[a, b, c, d, e] for a, b, c, d, e in zip(f, m6, p6, me, pe)])


if __name__ == "__main__":
    main()
