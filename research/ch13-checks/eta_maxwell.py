"""Eta of U-235 averaged over a Maxwell spectrum between 20 and 100 C.

Data: ENDF/B-VIII.0 at 294 K (HDF5 library file U235.h5, not kept here).
Usage: python eta_maxwell.py PATH_TO_U235.h5
The result says only how eta of U-235 itself moves when the temperature of a
pure Maxwell spectrum moves. It contains no slowing-down tail and no other
absorber.
"""
import sys

import h5py
import numpy as np

KB = 8.617333e-5          # eV/K
NU = 2.4298               # prompt + delayed neutrons per thermal fission
ECUT = 3.0                # eV, upper end of the integral

g = h5py.File(sys.argv[1], "r")["U235"]
E = g["energy"]["294K"][:]


def column(mt):
    d = g["reactions"][f"reaction_{mt:03d}"]["294K"]["xs"]
    a = np.zeros(len(E))
    i = int(d.attrs["threshold_idx"])
    a[i:i + len(d)] = d[:]
    return a


fis, cap = column(18), column(102)
print("energy eV   eta of U-235")
for e in (0.01, 0.0253, 0.06, 0.10, 0.15):
    f, c = np.interp(e, E, fis), np.interp(e, E, cap)
    print(f"{e:9.4f}   {NU * f / (f + c):.4f}")
print()
e = np.logspace(-5, np.log10(ECUT), 40001)
f, c = np.interp(e, E, fis), np.interp(e, E, cap)
print("T C      eta, Maxwell flux")
val = {}
for t in (20, 38, 50, 100):
    w = e * np.exp(-e / KB / (t + 273.15))
    F, C = np.trapezoid(f * w, e), np.trapezoid(c * w, e)
    val[t] = NU * F / (F + C)
    print(f"{t:3d}      {val[t]:.5f}")
print(f"d ln eta/dT, 38 to 50 C ... {1e5 * np.log(val[50] / val[38]) / 12:+.2f} 1e-5/K")
