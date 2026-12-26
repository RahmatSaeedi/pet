"""Chapter 10 slab teaching problem (A-180): fresh LEU fuel slab, reflected
on both faces, height of the HRR as transverse leakage (B_z^2 from the
benchmark extrapolated height), infinite in the other direction."""
from __future__ import annotations

from common import bz2, data, fuel, model, water, graphite, beryllium


def mats():
    b = bz2()
    f = model.with_transverse(fuel("bu0"), b)
    refl = {m.name: model.with_transverse(m, b)
            for m in (water(), graphite(), beryllium())}
    return f, refl


def thickness() -> float:
    """Benchmark water width (3 element widths in x), cm."""
    return data.reg("hrr.water_reflector_x_mm") / 10.0


def test_halfwidth() -> float:
    return data.reg("ch10.slab_test_halfwidth_cm")
