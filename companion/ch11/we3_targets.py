"""WE 11-3 (A): reactivity worth of illustrative Lu-176, Cu and Te targets
at the centre of the HRR flux trap (P1, core midplane).

First-order point formula (eq-ch11-sample) with the danger coefficients
of the HRR model; dollars with beta_eff of the register (ANL). Check: the
same strengths smeared over a square of one third of a pitch in the trap
centre of the 2D model, re-solved exactly and to first order.
"""
from __future__ import annotations

from common import R, model, hrr_solution, axial, patch_cells
from homayoun.report import Report
from targets import target, positions, thermal_factor, te_resonance

NAMES = ["Lu", "Cu", "Te"]


def smeared(sol, xy, s, ax, boost=1.0):
    """2D mesh with the 3D strengths s (cm^2) smeared over the square of one
    third of a pitch around xy: dSigma_g = boost s_g ax / area (per cm height)."""
    mesh = sol["mesh"]
    ii, jj = patch_cells(mesh, xy)
    area = sum(mesh.dx[i] * mesh.dy[j] for i in ii for j in jj)
    mats = list(mesh.mats)
    im = mesh.imat.copy()
    base = mats[im[jj[0], ii[0]]]
    mats.append(model.add_absorption(base, tuple(boost * sg * ax / area for sg in s), "target"))
    for i in ii:
        for j in jj:
            im[j, i] = len(mats) - 1
    return mesh.with_mats(imat=im, mats=mats)


# [start: solve]
def solve():
    s = hrr_solution()
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    beta = R("hrr.beta_eff")
    xy = positions(s["mesh"])["P1"]
    rows, checks = [], []
    for nm in NAMES:
        t = target(nm)
        w = [model.point_worth(s, xy, (t["s"][0], 0.0), ax),
             model.point_worth(s, xy, (0.0, t["s"][1]), ax)]
        w = [v + 0.0 for v in w]               # no negative zero in print
        tot = sum(w)
        rows.append((nm, t["mass_g"], t["s"][1], w[0], w[1], tot,
                     model.pcm(tot), 100 * model.dollars(tot, beta)))
        for boost in (1.0, 100.0):
            p = model.perturb(s, smeared(s, xy, t["s"], ax, boost))
            checks.append((nm, boost, tot * boost, p["first"], p["exact"]))
    return ax, beta, rows, checks
# [end: solve]


def ch6_lu_g() -> dict:
    """Westcott g of Lu-176 rebuilt by Chapter 6 from resonance parameters:
    {T in C: g} from the temperature table of we2_maxwell_avg.txt, and the
    rebuilt g at 293.6 K from we12_data_record.txt (read by row name)."""
    import os
    from homayoun.report import ROOT
    base = os.path.join(ROOT, "companion", "ch06", "expected")
    gT = {}
    rows = False
    for line in open(os.path.join(base, "we2_maxwell_avg.txt"), encoding="utf-8"):
        if line.startswith("T C"):
            rows = True
            continue
        p = line.split()
        if rows and len(p) == 4 and p[0].isdigit():
            gT[int(p[0])] = float(p[2])
    for line in open(os.path.join(base, "we12_data_record.txt"), encoding="utf-8"):
        # the table row only: name, two spaces or more, then the sources
        # (a later heading of that file also starts with "Lu-176 g")
        if line.startswith("Lu-176 g  ") and "rb" in line:
            gT["rebuilt_293.6K"] = float(line.split()[-2])
    return gT


def sensitivity():
    """Lu target: 1/v assumption (g = 1); Ch 6's rebuilt g instead of the
    Atlas value; and the moderator temperature AT FIXED NEUTRON DENSITY.
    For a 1/v absorber the rate N sigma0 v0 n does not depend on the
    spectrum temperature; only the Westcott g of Lu-176 changes, so the
    Lu-176 thermal part scales with g(T)/g(20 C) (Ch 6 values)."""
    s = hrr_solution()
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    xy = positions(s["mesh"])["P1"]
    t = target("Lu")
    base = model.point_worth(s, xy, t["s"], ax)
    from common import xs
    g = xs("Lu-176", "g_g")
    lu176 = t["parts"][0][1] * t["parts"][0][2] * 1e-24
    other = t["s"][1] - lu176

    def with_g(factor):
        return model.point_worth(s, xy, (t["s"][0], other + lu176 * factor), ax)

    gT = ch6_lu_g()
    rows = [("1/v assumption (g = 1)", with_g(1.0 / g)),
            ("Ch 6 rebuilt g = %.4f" % gT["rebuilt_293.6K"],
             with_g(gT["rebuilt_293.6K"] / g))]
    for T in (38, 60):
        rows.append(("same n, %d C: g x %.4f" % (T, gT[T] / gT[20]),
                     with_g(gT[T] / gT[20])))
    return base, g, rows


def main():
    ax, beta, rows, checks = solve()
    r = Report()
    r.kv("thermal-group factor (sqrt(pi)/2)", thermal_factor(), ".4f")
    r.kv("beta_eff (ANL, LEU)", beta, ".6f")
    r.line()
    r.table(["target", "mass g", "s2 cm2", "drho fast", "drho thermal",
             "drho", "pcm", "cents"],
            [list(t) for t in rows],
            ["s", ".3g", ".4f", ".2e", ".2e", ".3e", ".2f", ".3f"])
    r.line()
    r.line("Check: strengths smeared over a third of a pitch in the 2D model")
    r.table(["target", "x strength", "point formula", "first order", "exact"],
            [list(t) for t in checks], ["s", ".0f", ".4e", ".4e", ".4e"])
    r.line()
    r.line("first order / exact - 1 at real strength:")
    for nm, boost, _, first, exact in checks:
        if boost == 1.0:
            r.kv(f"{nm} target", 100 * (first / exact - 1), ".2f", "%")
    base, g, srows = sensitivity()
    r.line()
    r.line("Sensitivity of the Lu target worth:")
    r.kv("base (Atlas g = %.3f, 20 C)" % g, model.pcm(base), ".2f", "pcm")
    for lab, w in srows:
        r.kv(lab, model.pcm(w), ".2f", "pcm")
    q = te_resonance()
    s = hrr_solution()
    d1 = model.danger(s, positions(s["mesh"])["P1"], 0, ax)
    r.line()
    r.line("Tellurium: what the zero of the fast group leaves out (NOT in the")
    r.line("worth above; the formula gives an upper value, no self-shielding)")
    r.kv("resonance integral, natural Te", q["I_nat"], ".1f", "b")
    r.kv("share of Te-123 in it", 100 * q["share_123"], ".0f", "%")
    r.kv("share of Te-123 in thermal capture", 100 * q["thermal_share_123"], ".0f", "%")
    r.kv("formula: sigma_1, s_1", f"{q['sigma1']:.1f} b, {q['s1']:.2f} cm2")
    r.kv("formula: extra worth at P1", -model.pcm(q["s1"] * d1), ".1f", "pcm")
    r.save("companion/ch11/expected/we3_targets.txt")


if __name__ == "__main__":
    main()
