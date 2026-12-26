"""Chapter 28 shared set-up: import paths."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report, write_csv  # noqa: E402,F401
import model  # noqa: E402

# Material constants of the copper stand-in foil and water: read by name.
RHO_CU = data.reg("materials28.rho_Cu_g_cm3")      # g/cm3
K_CU = data.reg("materials28.k_Cu_W_cm_K")         # W/(cm K)
C_CU = data.reg("materials28.c_Cu_J_g_K")          # J/(g K)
C_WATER = data.reg("materials28.c_water_J_g_K")    # J/(g K)
