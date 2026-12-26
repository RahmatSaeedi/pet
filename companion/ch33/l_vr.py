"""Lesson h-vr / WE 33-10: variance reduction in a one-speed slab, checked
against the Chapter 7 S_N program; and the point-detector estimator (infinite
variance) against the shell track-length estimator."""
import numpy as np

import common as C
import model_adv as A
import model_layers as L
import wall_runs as W
from common import m


# [start: solve]
def slab_compare():
    """(S_N reference, rows): analog, implicit capture, weight windows with
    I(x) = exp(kappa x).  FOM = 1 / (R^2 x Mflights) for ONE run of n histories."""
    s = C.reg("vr_slab")
    T, c, n = s["thickness_mfp"], s["scattering_ratio"], s["n_hist"]
    ref = A.slab_transmission_sn(T, c, cells=300, angles=16)
    rows = []
    for meth in ("analog", "implicit"):
        x = A.slab_transmission(T, c, n, seed=s["seed"], method=meth)
        rows.append({"method": meth, "T": x["T"], "se": x["se"], "hits": x["hits"], "flights": x["flights"],
                     "fom": x["fom"], "runs": 1})
    for k, v in W.load()["window"].items():
        r1 = v["se_T"] * v["runs"] ** 0.5 / v["T"]                    # relative error of one run
        rows.append({"method": f"window {k}", "T": v["T"], "se": v["se_T"], "hits": v["hits"],
                     "flights": v["flights"], "fom": 1.0 / (r1 ** 2 * v["flights"] / 1e6), "runs": v["runs"]})
    return ref, rows


def analog_fom(T, flights_per_history):
    """The expected FOM of analog tracking: R^2 = (1 - T) / (N T)."""
    return T / (1.0 - T) / (flights_per_history / 1e6)
# [end: solve]


def estimators():
    """Same infinite-medium problem, two estimators, concrete 1 MeV:
    (depth, B shell, rel se, B point detector, rel se)."""
    case, d = C.load_case("concrete", 1.0), W.load()["nee"]["point detector"]
    return [(float(x), float(C.b_at(case, x)), float(np.interp(x, case["mfp"], case["se"] / case["B"])),
             d[f"B{x}"], d[f"se_B{x}"] / d[f"B{x}"]) for x in (1, 3, 5)]


def main():
    r = C.Report()
    ref, rows = slab_compare()
    s = C.reg("vr_slab")
    k0 = L.decay_constant(s["scattering_ratio"])
    r.line(f"One-speed slab T=15 mfp, c=0.7: S_N (Chapter 7) transmission {ref:.4e}")
    r.line(f"decay constant of the infinite medium: {k0:.4f} per mfp, exp(15 k) = {np.exp(15 * k0):.3e}")
    r.table(["method", "runs", "T", "rel se", "hits", "Mflights", "FOM", "vs S_N"],
            [[x["method"], x["runs"], x["T"], x["se"] / x["T"], x["hits"], x["flights"] / 1e6, x["fom"],
              x["T"] / ref - 1.0] for x in rows], ["s", "d", ".3e", ".3f", ".0f", ".2f", ".3g", "+.1%"])
    a = rows[0]
    fph = a["flights"] / s["n_hist"]
    r.line(f"analog, expected: hits {ref * s['n_hist']:.2f}, flights per history {fph:.2f}, "
           f"FOM {analog_fom(ref, fph):.2f}")
    best = max(rows[2:], key=lambda x: x["fom"])
    r.line(f"best window / analog = {best['fom'] / analog_fom(ref, fph):.0f}")
    r.line("FOM of one run; hits and flights per run; rel se of the mean of all runs")
    r.line()
    r.line("Concrete 1 MeV buildup: shell track-length against point detector")
    r.table(["mfp", "B shell", "rel se", "B point", "rel se"], [list(x) for x in estimators()],
            [".0f", ".3f", ".4f", ".3f", ".4f"])
    r.save("companion/ch33/expected/l_vr.txt")


if __name__ == "__main__":
    main()
