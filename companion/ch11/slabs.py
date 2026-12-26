"""Chapter 11 slab problems shared by lessons and examples (A-204):
a one-group bare slab and a symmetric water-reflected slab, in one or two
groups, built from the Ch 10 EIR constants."""
from __future__ import annotations

from common import R, model, eir_fuel, reflector


def fuel_2g():
    return eir_fuel(R("ch11.slab_burnup_pct"))


def water_2g():
    return reflector("water")


def bare_1g():
    m = model.collapse_one_group(fuel_2g())
    a = R("ch11.slab_bare_cm")
    h = R("ch11.slab_cell_cm")
    return m, a, model.slab_mesh([(a, int(round(a / h)), m)])


def reflected(groups: int = 2):
    """Water | core | water, phi = 0 on the outer faces. Returns
    (mesh, x of the core faces (left, right), materials)."""
    f, w = fuel_2g(), water_2g()
    if groups == 1:
        f, w = model.collapse_one_group(f), model.collapse_one_group(w)
    c = 2 * R("ch11.slab_core_half_cm")
    t = R("ch11.slab_reflector_cm")
    h = R("ch11.slab_cell_cm")
    mesh = model.slab_mesh([(t, int(round(t / h)), w), (c, int(round(c / h)), f),
                            (t, int(round(t / h)), w)])
    return mesh, (t, t + c), (f, w)
