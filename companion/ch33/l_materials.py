"""Lesson d4: five shielding materials on ONE basis.  Narrow beam, no coherent
scattering: HVL and TVL (cm), the mass thickness of 10 TVL (g/cm2), and the
two rankings (by thickness, by mass) that reverse each other."""
import math
import os

import numpy as np

import common as C
from common import m
from homayoun.report import ROOT

ENERGIES = [0.1, 0.3, 0.511, 1.0, 2.0]
NAMES = ["lead", "iron", "concrete", "water", "lead_glass"]
RHO_PB = 11.35


def media():
    """The five media; lead from 0.03 MeV, so 0.1 MeV is above the K edge."""
    out = {}
    for k in NAMES:
        out[k] = (m.Medium("lead", {"Pb": 1.0}, RHO_PB, e_min=0.03)
                  if k == "lead" else m.make_medium(k))
    return out


# [start: solve]
def compare(med):
    """Per medium and energy: mu/rho, HVL, TVL, mass thickness of 10 TVL."""
    rows = []
    for E in ENERGIES:
        for name, md in med.items():
            mu = float(md.mu(E))
            mu_rho = mu / md.rho
            tvl = math.log(10.0) / mu
            rows.append((E, name, mu_rho, math.log(2.0) / mu, tvl,
                         10.0 * tvl * md.rho))
    return rows


def rankings(rows):
    """Order of the media at each energy: thinnest first and lightest first."""
    out = {}
    for E in ENERGIES:
        sel = [r for r in rows if r[0] == E]
        thin = [r[1] for r in sorted(sel, key=lambda r: r[4])]
        light = [r[1] for r in sorted(sel, key=lambda r: r[5])]
        out[E] = (thin, light)
    return out
# [end: solve]


def lead_scan(med):
    """Lead against the others per unit mass: mu/rho on a fine energy grid."""
    grid = np.exp(np.linspace(math.log(0.15), math.log(10.0), 600))
    pb = med["lead"]
    mur = {k: np.array([float(med[k].mu(e)) / med[k].rho for e in grid])
           for k in NAMES}
    i_min = int(np.argmin(mur["lead"][grid > 0.2])) + int(np.sum(grid <= 0.2))
    cross = {}
    for other in ("iron", "concrete", "water"):
        d = mur["lead"] - mur[other]
        flips = [(float(grid[i]), float(grid[i + 1]))
                 for i in range(len(d) - 1) if d[i] * d[i + 1] < 0]
        cross[other] = flips
    sh = {}
    for E in (0.511, 1.0, 2.0, 3.0, 5.0, 10.0):
        mu = float(pb.mu(E))
        sh[E] = [float(pb.mu(E, k)) / mu for k in ("incoh", "pe", "pair")]
    return grid, mur, i_min, cross, sh


def compton_per_electron(med):
    """Compton mass coefficient over Z/A at 1 MeV.  Z/A: NIST compound
    tables (water, concrete), Z over the book's atomic weight (iron); for
    lead the Z/A that the ratio of water implies is printed instead."""
    from homayoun import data
    aw = data.nuclear()["atomic_weight"]["Fe"]["value"]
    zoa = {"water": m.nist_compound("water")["z_over_a"],
           "concrete": m.nist_compound("concrete")["z_over_a"],
           "iron": 26.0 / aw}
    out = []
    for k, z in zoa.items():
        c = float(med[k].mu(1.0, "incoh")) / med[k].rho
        out.append((k, c, z, c / z))
    ref = out[0][3]
    c = float(med["lead"].mu(1.0, "incoh")) / RHO_PB
    out.append(("lead (Z/A implied)", c, c / ref, ref))
    return out


def main():
    med = media()
    r = C.Report()
    rows = compare(med)
    r.line("Five media, narrow beam, no coherent scattering (10 TVL = 1e-10)")
    r.table(["E MeV", "medium", "mu/rho", "HVL cm", "TVL cm", "10TVL g/cm2"],
            [list(x) for x in rows], [".3f", "s", ".5f", ".3f", ".2f", ".1f"])
    r.line()
    r.line("Order at each energy: thinnest first | lightest first")
    for E, (thin, light) in rankings(rows).items():
        r.line(f"{E:5.3f} thin  " + " < ".join(thin))
        r.line(f"{'':5} light " + " < ".join(light))
    grid, mur, i_min, cross, sh = lead_scan(med)
    r.line()
    r.line("Lead mu/rho: fall from 1 MeV to its minimum, and the crossings")
    mu1 = float(med["lead"].mu(1.0)) / RHO_PB
    r.line(f"minimum of lead mu/rho (0.2 to 10 MeV): {mur['lead'][i_min]:.5f}"
           f" cm2/g at {grid[i_min]:.2f} MeV")
    r.line(f"lead mu/rho at 1 MeV: {mu1:.5f}; minimum / that - 1 = "
           f"{mur['lead'][i_min] / mu1 - 1.0:+.1%}")
    for other, fl in cross.items():
        txt = "; ".join(f"{a:.2f}-{b:.2f}" for a, b in fl) or "none"
        r.line(f"lead mu/rho crosses {other} between (MeV): {txt}")
    r.line()
    r.line("Lead: share of mu by process")
    r.table(["E MeV", "incoh", "photo", "pair"],
            [[E] + v for E, v in sh.items()], [".3f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Compton share of mu/rho at 1 MeV, divided by Z/A (electrons)")
    zoa = compton_per_electron(med)
    r.table(["medium", "Compton cm2/g", "Z/A", "ratio"],
            [list(x) for x in zoa], ["s", ".5f", ".5f", ".5f"])
    from homayoun import data
    re_fm = (data.constant("alpha") * data.constant("hbar_c_MeVfm")
             / m.ME_C2)
    sig = float(m.kn_total_per_electron(1.0)) * re_fm ** 2 * 1e-26
    r.line(f"r_e = {re_fm:.4f} fm; sigma_KN(1 MeV) = {sig * 1e24:.4f} b; "
           f"N_A sigma_KN = {m.NA * sig:.5f} cm2/g")
    r.save("companion/ch33/expected/l_materials.txt")


if __name__ == "__main__":
    main()
