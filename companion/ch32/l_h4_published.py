"""Lesson j-neutrons: the neutrons of the WHOLE water target, as published
(Konheiser et al., arXiv:1903.02453, open data doi 10.14278/rodare.114), next
to this chapter's count of one reaction. Nothing is fitted; the yields are
read, the mean energy and the shares are integrated from the data bins."""
import os

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import ROOT

P = data.nuclear()["h218o_neutrons"]
EDGES = np.array(P["edges_MeV"])
d = "companion/ch32/expected/"
BANDS = (0.0, 1.0, 5.0, 30.0)


def spectrum(code):
    """(bin yields per proton, total with the part below the first edge)"""
    y = np.array(P[code], float)
    return y, float(y.sum() + P["below_first_edge"][code])


def share_above(code, E):
    """Share of all neutrons above E; the bin that holds E is split evenly.
    Below the first edge the data give one number only, so there E = 0."""
    if E <= 0.0:
        return 1.0
    y, tot = spectrum(code)
    lo, hi = EDGES[:-1], EDGES[1:]
    return float((y * np.clip((hi - E) / (hi - lo), 0, 1)).sum()) / tot


def mean_energy(code):
    y, tot = spectrum(code)
    return float((y * 0.5 * (EDGES[:-1] + EDGES[1:])).sum()) / tot


def main():
    r = c.Report()
    pps = c.printed(d + "l_h_cyc.txt", "protons per second")
    uA = c.printed(d + "l_h_cyc.txt", "beam current per target (Ch 28 key)")
    ours = c.printed(d + "l_h_cyc.txt", "neutrons per second, one target") / uA
    r.kv("this chapter, 18O(p,n)18F only", ours, ".3e", "1/(s uA)")
    r.kv("  per proton", c.printed(d + "l_h_cyc.txt", "F-18 per proton, after one foil (Ch 28)"), ".3e")
    # the channel that opens above the main one: 18O(p,pn)17O, from atomic mass excesses (AME2020)
    Sn = data.mass_excess("O-17") + data.mass_excess("n") - data.mass_excess("O-18")
    r.kv("neutron separation energy of 18O", Sn, ".3f", "MeV")
    r.kv("threshold of 18O(p,pn)17O", Sn * (17.999160 + 1.007276) / 17.999160, ".2f", "MeV")
    rows = []
    for k in ("MCNP6", "FLUKA"):
        tot = spectrum(k)[1]
        rows.append([k, tot, tot * P["protons_per_s_uA"], P["yield_simulated"][k], mean_energy(k),
                     share_above(k, 5.0), share_above(k, 5.0) * tot])
    r.table(["code", "n/proton", "x p/s", "printed", "mean MeV", "above 5", "n/p above 5"], rows,
            ["", ".3e", ".2e", ".2e", ".2f", ".3f", ".2e"])
    s5 = c.printed(d + "l_h3_nspec.txt", "share above 5 MeV, cyclotron")
    r.kv("this chapter, share above 5 MeV", s5, ".3f")
    r.kv("this chapter, neutrons per proton above 5 MeV", s5 * ours * uA / pps, ".2e")
    r.line()
    r.line("published over this chapter")
    q = P["yield_measured_quoted"]
    for lab, v in (("measured, near the 18F channel", q["iaea_18F_channel"]), ("measured, Hagiwara corrected", q["hagiwara_corrected"]),
                   ("MCNP6", P["yield_simulated"]["MCNP6"]), ("FLUKA", P["yield_simulated"]["FLUKA"])):
        r.kv("  " + lab, v / ours, ".2f")
    r.line()
    # three energy bands, neutrons per 1000 protons
    csv = np.loadtxt(os.path.join(ROOT, "diagrams", "data", "ch32-nspec.csv"), delimiter=",", skiprows=1)
    Y = ours * uA / pps
    rows = []
    for a, b in zip(BANDS[:-1], BANDS[1:]):
        k = (csv[:, 0] >= a) & (csv[:, 0] <= b)
        rows.append([f"{a:g}-{b:g}", 1e3 * Y * float(np.trapezoid(csv[k, 1], csv[k, 0]))]
                    + [1e3 * spectrum(z)[1] * (share_above(z, a) - share_above(z, b)) for z in ("MCNP6", "FLUKA")])
    r.table(["MeV", "this chapter", "MCNP6", "FLUKA"], rows, ["", ".2f", ".2f", ".2f"])
    r.line("neutrons per 1000 protons")
    # room flux with every pair (yield, measured c)
    A = c.printed(d + "l_h_cyc.txt", "vault wall area") * 1e4
    n = int(c.reg("cyclotron_beam")["n_beams"])
    r.line()
    r.line("slow flux of the room, phi = c S / A, with the measured c 1.33 to 2.80")
    rows = []
    for lab, y in (("this chapter", ours), ("measured low", q["iaea_18F_channel"]), ("measured high", q["hagiwara_corrected"]),
                   ("MCNP6", P["yield_simulated"]["MCNP6"]), ("FLUKA", P["yield_simulated"]["FLUKA"])):
        rows.append([lab, y * uA * n, 1.33 * y * uA * n / A, 2.80 * y * uA * n / A])
    r.table(["yield", "S 1/s", "c = 1.33", "c = 2.80"], rows, ["", ".2e", ".1e", ".1e"])
    r.save(c.out("l_h4_published"))
    # figure: neutrons per 1000 protons and MeV, both curves on one scale
    g = np.arange(0.0, 16.01, 0.25)
    cum = {k: np.array([share_above(k, x) * spectrum(k)[1] for x in g]) for k in ("MCNP6", "FLUKA")}
    mid = 0.5 * (g[:-1] + g[1:])
    own = np.interp(mid, csv[:, 0], csv[:, 1]) * Y * 1e3
    np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-nspec-all.csv"),
               np.column_stack([mid, own] + [-np.diff(cum[k]) / np.diff(g) * 1e3 for k in ("MCNP6", "FLUKA")]),
               delimiter=",", header="E,own,mcnp,fluka", comments="", fmt="%.6g")


if __name__ == "__main__":
    main()
