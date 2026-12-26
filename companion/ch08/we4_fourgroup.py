"""WE 8-4 (N): four-group infinite-medium spectrum and k-infinity.

Four-group constants of the HRR-like mixture (collapsed from the fine-group
toy library, A-143 bounds). Solved two ways: directly ((Sigma_t - S^T) phi =
chi) and by fission-source (power) iteration. Prints the constants, the
spectrum per group and per unit lethargy, and the iteration history.
"""
from __future__ import annotations

import math

import numpy as np

import finegroup as fgm
from common import data, mixture, model
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    bounds = data.reg("slowing08.four_group_bounds_eV")
    fg = fgm.build(mixture(), T)
    groups = fgm.broad_map(fg["edges"], bounds)
    c = fgm.collapse_all(fg, groups)
    k_d, phi_d = fgm.k_of(c)
    k_p, phi_p, hist = model.power_iteration(c["sig_t"], c["S"],
                                             c["nu_sig_f"], c["chi"])
    return fg, bounds, groups, c, k_d, phi_d, k_p, phi_p, hist
# [end: solve]


def main():
    fg, bounds, groups, c, k_d, phi_d, k_p, phi_p, hist = solve()
    r = Report()
    r.line("Four-group constants (1/cm) of the HRR-like mixture, 293.6 K")
    r.table(["g", "E_low (eV)", "chi", "Sigma_t", "Sigma_a", "nuSigma_f"],
            [[g + 1, format(bounds[g + 1], ".4g"), c["chi"][g], c["sig_t"][g],
              c["sig_a"][g], c["nu_sig_f"][g]] for g in range(4)],
            ["d", "s", ".4f", ".5f", ".4e", ".4e"])
    r.line()
    r.line("Scattering matrix Sigma_s(g -> g') (1/cm)")
    r.table(["from \\ to", "1", "2", "3", "4"],
            [[str(g + 1)] + list(c["S"][g]) for g in range(4)],
            ["s", ".4e", ".4e", ".4e", ".4e"])
    r.line()
    du = [math.log(bounds[g] / bounds[g + 1]) for g in range(3)]
    tot = phi_d.sum()
    r.line("Spectrum (direct solution, per fission neutron)")
    r.table(["g", "phi_g", "share", "phi per lethargy"],
            [[g + 1, phi_d[g], phi_d[g] / tot, (phi_d[g] / du[g]) if g < 3 else "-"]
             for g in range(4)],
            ["d", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("k-inf, direct four-group solve", k_d, ".6f")
    r.kv("k-inf, power iteration", k_p, ".6f")
    r.kv("power iterations to 1e-10", len(hist), "d")
    r.kv("k after iterations 1, 2, 3", ", ".join(f"{x:.5f}" for x in hist[:3]))
    r.kv("k-inf, fine-group library", fg["k_direct"], ".6f")
    r.kv("thermal share of fissions",
         c["nu_sig_f"][3] * phi_d[3] / np.dot(c["nu_sig_f"], phi_d), ".4f")
    r.save("companion/ch08/expected/we4_fourgroup.txt")
    # spectrum figure: ultra-fine phi per unit lethargy (per source neutron)
    sp = fg["sp"]
    E, phi = sp["E"], sp["phi"]
    edges = np.logspace(math.log10(0.625), math.log10(2.0e7), 400)
    idx = np.clip(np.searchsorted(edges, E) - 1, 0, len(edges) - 2)
    num = np.bincount(idx, weights=phi * sp["du"], minlength=len(edges) - 1)
    den = np.bincount(idx, weights=sp["du"], minlength=len(edges) - 1)
    ok = den > 0
    mids = np.sqrt(edges[:-1] * edges[1:])
    write_csv("diagrams/data/ch08-spectrum.csv", ["E", "phi"],
              [[mids[i], num[i] / den[i]] for i in range(len(mids)) if ok[i]])
    k = phi_d.sum()  # normalisation to the ultra-fine source: phi_d is per fission
    scale = fg["phi"][:-1].sum() / phi_d[:3].sum()
    rows = []
    for g in range(3):
        v = phi_d[g] * scale / du[g]
        rows += [[bounds[g + 1], v], [bounds[g], v], [bounds[g], float("nan")]]
    write_csv("diagrams/data/ch08-spectrum-4g.csv", ["E", "phi"], rows)


if __name__ == "__main__":
    main()
