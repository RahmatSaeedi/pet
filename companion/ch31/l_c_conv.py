"""Lesson c-conventions: the same capture rates by four routes, at the three
Chapter 6 teaching positions, so the k0 (Hogdahl) route can be judged against a
route that does NOT use f, alpha or Q0:

  direct   integral of sigma(E) phi(E) over the Chapter 6 composite spectrum
           (resonance-rebuilt sigma(E), Maxwellian + 1/E + fission joined)
  Hogdahl  sigma0 phi_th (1 + Q0/f)                 [f and Q0 route]
  Hog.+g   the same with g(T) sigma0 in the thermal term (needed for Lu-176)
  Westcott phi_W sigma0 (g + r s0)                  [g and s0 route]

The ratios do not depend on the absolute flux, so the Chapter 6 teaching
positions (same f as the Chapter 26 keys) are used by their ratios only.
Output: expected/l_c_conv.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, load, m

m6 = load(6, "model")
inp6 = load(6, "inputs")
lc6 = load(6, "lesson_conventions")

NUC = ["Au-197", "Co-59", "Lu-176"]
POS = ["pneumatic", "graphite reflector", "flux trap", "in-core"]


# [start: routes]
def routes(nuc, pos, t_k):
    r = lc6.rates(nuc, pos, t_k)
    d = r["direct"]
    return {"nuc": nuc, "g": r["g"], "s0": r["s0"], "i0": r["i0"], "s0w": r["s0_w"],
            "direct": d, "hog": r["hog"] / d - 1, "hog_g": r["hog_g"] / d - 1,
            "west": r["west"] / d - 1, "q0": r["i0"] / r["s0"]}
# [end: routes]


def main():
    t_k = inp6.reg("hrr.inlet_temperature") + 273.15
    rep = Report()
    rep.line(f"Chapter 6 composite spectra, T = {t_k:.2f} K")
    rep.line("differences are on the DIRECT-integral base")
    rows = []
    store = {}
    for pn in POS:
        pos = inp6.position(pn)
        for n in NUC:
            r = routes(n, pos, t_k)
            store[(pn, n)] = r
            rows.append([pn, pos["f"], n, r["g"], r["q0"], r["hog"] * 100,
                         r["hog_g"] * 100, r["west"] * 100])
    rep.table(["position", "f", "nuclide", "g(T)", "Q0", "Hog %", "Hog+g %",
               "West %"], rows, ["s", ".1f", "s", ".4f", ".2f", "+.1f", "+.1f", "+.1f"])
    rep.line()
    rep.line("rate ratio Co-59 / Au-197 (a k0-type ratio), four routes")
    rows = []
    for pn in POS:
        a, b = store[(pn, "Co-59")], store[(pn, "Au-197")]
        rows.append([pn, a["direct"] / b["direct"],
                     a["direct"] * (1 + a["hog"]) / (b["direct"] * (1 + b["hog"])),
                     a["direct"] * (1 + a["west"]) / (b["direct"] * (1 + b["west"]))])
    rep.table(["position", "direct", "Hogdahl", "Westcott"], rows,
              ["s", ".5f", ".5f", ".5f"])
    rep.line()
    rep.line("bias of the ratio on the direct base, percent")
    rows = [[r[0], 100 * (r[2] / r[1] - 1), 100 * (r[3] / r[1] - 1)] for r in rows]
    rep.table(["position", "Hogdahl", "Westcott"], rows, ["s", "+.2f", "+.2f"])
    rep.line()
    # Q0(alpha): the epithermal shape correction for Au and Co at alpha = 0.06
    rep.line("Q0(alpha), Chapter 6 I0(alpha), E_Cd = 0.5 eV")
    rows = []
    for n in ("Au-197", "Co-59"):
        rr = inp6.resonances(n)
        er = m6.effective_er(rr["rows"], rr["awr"], rr["spin"])
        s0, i0 = c.xs(n, "sigma_g"), c.xs(n, "I_g")
        rows.append([n, er] + [m.q0_alpha(s0, i0, er, a) for a in (0.0, 0.03, 0.06, -0.03)])
    rep.table(["nuclide", "E_r eff eV", "alpha 0", "0.03", "0.06", "-0.03"], rows,
              ["s", ".2f", ".3f", ".3f", ".3f", ".3f"])
    rep.save("companion/ch31/expected/l_c_conv.txt")


if __name__ == "__main__":
    main()
