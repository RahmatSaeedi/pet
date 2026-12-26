"""WE 33-7: capture gammas of a hydrogenous backing, with and without a borated layer.

Teaching model: neutrons strike the layer normally; the layer absorbs the
fraction 1 - exp(-Sigma_a t); the rest is absorbed in a hydrogenous backing
(all captures in hydrogen, one 2.2246 MeV photon each); no energy is left in
the recoil correction.  Boron captures give a 0.4776 MeV photon in the
alpha-1 branch.  Concrete's Si, Ca, Fe lines are NOT modelled (open item).
"""
import math

import common as C
import l_neutron as N
from common import m

E_H = 2.2246
E_B = 0.4776


# [start: solve]
def solve(layer_cm=None, branch=None, b10_scale=1.0):
    s = C.reg("capture")
    aH, aB, fB, L = N.poly_layer()
    aB = aB * b10_scale
    fB = aB / (aH + aB)
    t_cm = s["borated_layer_cm"] if layer_cm is None else layer_cm
    f_abs = 1.0 - math.exp(-(aH + aB) * t_cm)
    br = N.BR_B10_ALPHA1 if branch is None else branch
    e_layer = fB * br * E_B + (1.0 - fB) * E_H
    k = lambda E: float(m.air_kerma_response(E))
    bare = E_H
    withb = f_abs * e_layer + (1.0 - f_abs) * E_H
    kb = f_abs * (fB * br * k(E_B) + (1 - fB) * k(E_H)) + (1 - f_abs) * k(E_H)
    return {"f_abs": f_abs, "e_layer": e_layer, "bare": bare, "with": withb,
            "ratio_energy": withb / bare, "ratio_kerma_weight": kb / k(E_H)}


def sensitivity():
    """(label, energy ratio, air-kerma ratio): one input changed at a time."""
    cases = [("base", {}), ("thick05", {"layer_cm": 0.5}),
             ("thick2", {"layer_cm": 2.0}), ("branch1", {"branch": 1.0}),
             ("branch09", {"branch": 0.9}), ("b10lo", {"b10_scale": 0.9})]
    out = []
    for lab, kw in cases:
        v = solve(**kw)
        out.append((lab, v["ratio_energy"], v["ratio_kerma_weight"]))
    return out


# [end: solve]


def main():
    r = C.Report()
    s = solve()
    r.table(["quantity", "value"],
            [["absorbed in 1 cm layer", f"{s['f_abs']:.4f}"],
             ["photon MeV per capture, layer", f"{s['e_layer']:.4f}"],
             ["photon MeV per neutron, bare", f"{s['bare']:.4f}"],
             ["photon MeV per neutron, with layer", f"{s['with']:.4f}"],
             ["energy ratio with/bare", f"{s['ratio_energy']:.4f}"],
             ["kerma-weighted ratio", f"{s['ratio_kerma_weight']:.4f}"]], ["s", "s"])
    r.line()
    r.line("Sensitivity (one input changed at a time):")
    r.table(["case", "energy ratio", "kerma ratio"],
            [list(x) for x in sensitivity()], ["s", ".4f", ".4f"])
    r.line()
    for E in (E_B, E_H):
        r.line(f"k_air({E} MeV) = E mu_en/rho (air) = "
               f"{float(m.air_kerma_response(E)):.6f} MeV cm2/g")
    r.save("companion/ch33/expected/we7_capture.txt")


if __name__ == "__main__":
    main()
