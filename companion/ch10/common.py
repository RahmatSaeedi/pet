"""Chapter 10 shared inputs: register keys in one place."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch10/model.py)

BURNUPS = ["bu0", "bu5", "bu10", "bu29", "bu48"]


def fuel(row: str = "bu0") -> "model.Mat":
    return model.fuel(f"LEU {row}", data.reg(f"hrr_xs2g.fuel_leu_{row}"))


def water() -> "model.Mat":
    return model.nonfuel("water", data.reg("hrr_xs2g.water"))


def graphite(corrected: bool = True) -> "model.Mat":
    """EIR two-group graphite; by default with the removal cross section
    whose exponent is corrected (A-189, D-103; evidence in WE 10-6)."""
    m = model.nonfuel("graphite", data.reg("hrr_xs2g.graphite"))
    if corrected:
        m = model.replace(m, S12=data.reg("ch10.graphite_s12_corrected"))
    return m


def beryllium() -> "model.Mat":
    return model.nonfuel("Be", data.reg("hrr_xs2g.beryllium"))


def position_area() -> float:
    """Area of one lattice position, cm^2 (77 x 81 mm pitch)."""
    a, b = (float(v) for v in data.reg("hrr.pitch").split("x"))
    return a * b / 100.0


def fuel_area() -> float:
    n = data.reg("hrr.n_standard") + data.reg("hrr.n_control")
    return n * position_area()


def trap_radius_one_position() -> float:
    return math.sqrt(data.reg("hrr.trap_positions") * position_area() / math.pi)


def height_ext() -> float:
    """Extrapolated height: active height plus the axial savings top and
    bottom (benchmark convention)."""
    return data.reg("hrr.active_height") / 10.0 + 2 * data.reg("hrr.axial_reflector_savings_cm")


def bz2() -> float:
    return (math.pi / height_ext()) ** 2


def refl_width() -> float:
    return data.reg("hrr.water_reflector_x_mm") / 10.0


def h_base() -> float:
    return data.reg("ch10.mesh_base_cm")


def hrr_solve(r_trap: float, fuel_mat=None, refl=None, trap=None, h=None):
    """Equivalent-cylinder solution (A-181) for a trap radius."""
    fuel_mat = fuel_mat or fuel()
    refl = refl or water()
    trap = trap or water()
    regions = model.hrr_regions(fuel_mat, refl, trap, r_trap, fuel_area(), refl_width())
    sol = model.fd_solve(regions, "cyl", h or h_base(), bz2(), "zero",
                         data.reg("ch10.tol_k"))
    ti = 0 if r_trap > 0 else None
    fi = 1 if r_trap > 0 else 0
    return sol, model.trap_metrics(sol, ti, fi)
