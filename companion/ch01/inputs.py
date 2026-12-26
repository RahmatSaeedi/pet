"""Chapter 1 inputs, read from the register (one place for every key)."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.decay import Stage  # noqa: E402
import model  # noqa: E402

T_HALF_F18 = data.half_life("F-18", "min")


def indications(names=None) -> list[model.Indication]:
    epi = data.register()["epi"]
    keys = names or [k for k, v in epi.items()
                     if isinstance(v, dict) and v.get("unit") == "I, f, n"]
    out = []
    for k in keys:
        i, f, n = epi[k]["value"]
        out.append(model.Indication(k, float(i), float(f), float(n)))
    return out


def fdg_indications() -> list[model.Indication]:
    return indications(data.reg("epi.fdg_indications"))


def hhmm(text: str) -> float:
    """'08:00' -> minutes after midnight."""
    h, m = text.split(":")
    return 60.0 * int(h) + int(m)


def clock(minutes: float) -> str:
    m = int(round(minutes))
    return f"{m // 60:02d}:{m % 60:02d}"


def stages_eob_to_release() -> list[Stage]:
    """EOB -> release: transfer, synthesis (decay-corrected yield), QC."""
    t_s = data.reg("fdg.synthesis_min")
    eta_dc = model.to_decay_corrected(data.reg("fdg.synthesis_yield_ndc"), t_s,
                                      T_HALF_F18)
    return [Stage("transfer", data.reg("fdg.transfer_min"), data.reg("fdg.transfer_eff")),
            Stage("synthesis", t_s, eta_dc),
            Stage("dispense+QC", data.reg("fdg.qc_min"), data.reg("fdg.qc_eff"))]
