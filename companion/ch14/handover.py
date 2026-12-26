"""Chapter 14 hand-over, read by name: the fission split of the burned core
and the worths of xenon and samarium in the benchmark core.

The older consumers (Chapters 15, 16, 19, 22, 24, 55) read the printed
outputs in expected/*.txt; those stay. Every entry here carries value, unit,
note, tag, source and retrieved (D-929). Writes expected/handover.json.
"""
from __future__ import annotations

import json
import os

import common as c
import l_coreworth as cw
import l_xemc
import lib_de
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch14", "expected", "handover.json")
BALANCE = ("IAEA-TECDOC-233 App. F-1, ANL neutron balance of the LEU core at "
           "the end of the cycle (tag b)")
RETRIEVED = "2026-12-11"


def three_d() -> dict:
    """Extra xenon at the peak from the printed table of l_xe3d.py (pcm)."""
    return {st: v["fine"] for st, v in l_xemc.peaks().items()}


def build() -> dict:
    out = {}
    peak3 = three_d()

    def put(key, value, unit, note, source):
        out[key] = dict(value=float(value), unit=unit, note=note, tag="m",
                        source=source, retrieved=RETRIEVED)

    folded = {"U-235": " (U-236 folded in, 0.0002)",
              "Pu-239": " (Pu-240 and Pu-242 folded in, below 0.0001)"}
    for nuc, share in lib_de.anl_eol_split().items():
        put(f"fission_share.core_eol.{nuc}", share, "fraction of all fissions",
            f"fissions in {nuc}{folded.get(nuc, '')} over all fissions of the "
            "core, end of cycle, mean burnup 29.2 %; the four shares sum to 1",
            BALANCE)
    model_src = ("Chapter 14 one-group share x W = 1.5; W from Chapter 10's "
                 "two-group core model (l_coreworth.py)")
    mw = c.data.reg("hrr.power")
    maps = {"bol": "start-of-cycle burnup map (standard elements at 5, 25 and 45 %)",
            "eol": "end-of-cycle burnup map (start of cycle + 5 %)"}

    def basis(st, phi):
        return (f"basis: equilibrium at {mw:g} MW, {maps[st]} of TECDOC-233 "
                f"F-0 through ANL's core-average thermal flux {phi:.3e} 1/cm2 s; "
                f"cross section at 20 C; W = {cw.W_CORE} holds for uniform fuel "
                "burnups of 0 to 48 % in Chapter 10's cylinder model, good to "
                "a few per cent")

    mc = c.reg14("xe_added_monte_carlo")
    tested = {"bol": "Monte Carlo of this book, other cross sections, xenon in "
                     f"blocks: {mc['position_pcm']:.0f} +- {mc['position_unc']:.0f} "
                     "pcm (the blocks take about 1 % off)",
              "eol": "No Monte Carlo value for this burnup map"}
    for st in ("bol", "eol"):
        s = cw.state(st)
        put(f"xenon.equilibrium.share_{st}", s["share"], "neutrons per neutron produced",
            "share of the produced neutrons that equilibrium Xe-135 absorbs at full "
            "power; this is NOT a reactivity worth", "Chapter 14 one-group balance")
        put(f"xenon.equilibrium.worth_in_core_{st}", -s["worth"], "delta rho",
            "reactivity with equilibrium xenon minus without, whole core; "
            + basis(st, s["inp"]["phi"]), model_src)
        put(f"xenon.peak.extra_worth_in_core_{st}",
            -s["worth"] * (s["ratio"] - 1.0), "delta rho",
            "extra xenon at the peak after a shutdown from full-power "
            "equilibrium, relative to equilibrium; no cooling. One-point model: "
            "the number of atoms is right, the worth is about 15 % low, "
            "because the added xenon appears where the power is high", model_src)
        put(f"xenon.peak.extra_worth_3d_{st}", -peak3[st] / 1e5, "delta rho",
            "the same quantity with xenon in every mesh cell from the local "
            "flux: three-dimensional two-group diffusion, EIR constants as "
            "published, benchmark burnup map. " + tested[st],
            "expected/l_xe3d.txt (l_xe3d.py); test: l_xemc.py")
    sm = lib_de.sm_inputs("bol")
    put("samarium.equilibrium.worth_in_core", -cw.W_CORE * sm["gP"] / sm["nu"],
        "delta rho", "reactivity with equilibrium Sm-149 minus without, whole core; "
        "U-235 yield only, so no plutonium yield; the equilibrium value does not "
        "depend on the flux or on the cross section; " + basis("bol", sm["phi"]),
        model_src)
    return out


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main() -> None:
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    for k, v in d.items():
        print(f"{k:44s} {v['value']:.5f} {v['unit']}")


if __name__ == "__main__":
    main()
