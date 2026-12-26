"""Checks of Chapter 29 whose second route is not this chapter's own
(expected/checks.txt).

1. Thick-target yields of IAEA-TECDOC-1211 (tables 5.2.1b, 5.1.1b, 5.1.2b):
   same recommended cross sections, but the IAEA's own stopping powers and
   integration. The printed yields stand one line below their energies in
   the document; the first value belongs to the first energy.
2. Lateral spreading: the closed form of a thin plate (no temperature
   difference through the copper) against the finite volumes."""
from __future__ import annotations

import math

import l29c as C
import setup29 as s
from setup29 import Report, data, m

E_CHARGE = 1.602176634e-19
# GBq/C, read 2026-12-23 from the PDF of the report, pages 159, 164 and 240
IAEA = {"C-11": {12: 2262, 15: 3675, 17: 4576, 18: 4931},
        "67Zn->Ga-67": {15: 24.3, 18: 29.1},
        "68Zn->Ga-67": {14: 1.1, 16: 6.2, 18: 15.0}}


def physical(y: float, nuc: str) -> float:
    """Atoms per proton -> activity per unit charge (GBq/C)."""
    return y * math.log(2) / data.half_life(nuc, "s") / E_CHARGE / 1e9


def yields() -> dict:
    aw = data.nuclear()["atomic_weight"]["Zn"]["value"]
    o = {}
    for e, ref in IAEA["C-11"].items():
        o[("C-11", e)] = (physical(m.thick_yield(
            "N-14(p,a)C-11", "N2", C.TH_N / C.AW_N, 4.0, e, s.RX_C11),
            "C-11"), ref)
    for e, ref in IAEA["67Zn->Ga-67"].items():
        o[("67Zn->Ga-67", e)] = (physical(m.thick_yield(
            "Zn-67(p,n)Ga-67", "Zn", 1 / aw, 1.9, e), "Ga-67"), ref)
    for e, ref in IAEA["68Zn->Ga-67"].items():
        o[("68Zn->Ga-67", e)] = (physical(m.thick_yield(
            "Zn-68(p,2n)Ga-67", "Zn", 1 / aw, 12.2, e), "Ga-67"), ref)
    return o


def fin() -> dict:
    """k t T'' = h T - q on |y| < a in a plate of half-width b."""
    import l29f as F
    z = F.zn_case()
    a, b = s.SPOT_MM / 2e3, F.WCH / 2
    k, t, h, q = s.K["Cu"], z["t_back"], z["h"], z["q_tot_peak"]
    ln = math.sqrt(k * t / h)
    mid = q / h * (1 - math.sinh((b - a) / ln) / math.sinh(b / ln))
    return {"L mm": ln * 1e3, "low": mid, "high": mid + q * t / k}


def main() -> None:
    r = Report().line("Physical yield, GBq/C: this chapter / IAEA tables")
    for (n, e), (v, ref) in yields().items():
        r.line(f"{n:12s} {e:3d} MeV {v:9.4g} {ref:9.4g} {v / ref - 1:+.3%}")
    for k, v in fin().items():
        r.kv("fin " + k, v, ".2f")
    r.save("companion/ch29/expected/checks.txt")


if __name__ == "__main__":
    main()
