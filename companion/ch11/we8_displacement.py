"""WE 11-8 (A/N): displacement worth: what a capsule does besides absorbing.

(a) The water density of the whole trap drops by a fraction (A-211):
    exact and first-order reactivity, and the first-order split into
    leakage, absorption and transfer (Sigma_12, moderation) terms.
(b) A capsule displaces a small volume of water at the trap centre
    (smeared over a square of one third of a pitch in the 2D model as a
    density drop, with the axial factor of a midplane sample).
(c) The same empty capsule at the other sites (it displaces the material of
    the site: water or graphite), and with the Lu and Te targets of WE 11-3.
"""
from __future__ import annotations

from common import R, model, hrr_solution, axial, patch_cells
from homayoun.report import Report
from targets import positions, target


def trap_drop(sol, frac):
    mesh = sol["mesh"]
    mats = list(mesh.mats)
    i = mesh.tags["index"]["trap"]
    mats[i] = model.scale_density(mats[i], 1.0 - frac, "trap-low")
    return mesh.with_mats(mats=mats)


def capsule(sol, volume, site="P1"):
    """Density drop of a square of one third of a pitch at a site, equivalent
    to removing `volume` cm3 of its material from a midplane point
    (f = V ax / area)."""
    mesh = sol["mesh"]
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    ii, jj = patch_cells(mesh, positions(mesh)[site])
    area = sum(mesh.dx[i] * mesh.dy[j] for i in ii for j in jj)
    f = volume * ax / area
    im = mesh.imat.copy()
    mats = list(mesh.mats) + [model.scale_density(mesh.mats[im[jj[0], ii[0]]],
                                                  1.0 - f, "capsule")]
    for i in ii:
        for j in jj:
            im[j, i] = len(mats) - 1
    return mesh.with_mats(imat=im, mats=mats), f


def terms_on_same_map(sol, mesh2):
    """First-order terms when mesh2 added one material: the base problem is
    rewritten on mesh2's map, with a copy of the original material in the
    changed cells, so that model.drho_terms sees the same map."""
    base = sol["mesh"]
    n0 = len(base.mats)
    if len(mesh2.mats) == n0:
        return model.drho_terms(sol, mesh2)
    changed = mesh2.imat == n0
    orig = base.mats[base.imat[changed][0]]
    s2 = dict(sol)
    s2["mesh"] = base.with_mats(imat=mesh2.imat, mats=list(base.mats) + [orig])
    return model.drho_terms(s2, mesh2)


# [start: solve]
def solve():
    s = hrr_solution()
    frac = R("ch11.trap_density_drop")
    m_a = trap_drop(s, frac)
    pa = model.perturb(s, m_a)
    ta = model.drho_terms(s, m_a)
    vol = R("ch11.capsule_volume_cm3")
    m_b, f = capsule(s, vol)
    pb = model.perturb(s, m_b)
    tb = terms_on_same_map(s, m_b)
    return frac, pa, ta, vol, f, pb, tb
# [end: solve]


def sites():
    """Empty capsule at P1 ... P5: exact worth, first-order terms, and the
    sum with the absorption of the Lu and of the Te target (first order)."""
    s = hrr_solution()
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    rows = []
    for p, xy in positions(s["mesh"]).items():
        m2, _ = capsule(s, R("ch11.capsule_volume_cm3"), p)
        ex = model.perturb(s, m2)["exact"]
        t = terms_on_same_map(s, m2)
        lu, te = (model.point_worth(s, xy, target(nm)["s"], ax) for nm in ("Lu", "Te"))
        rows.append([p] + [model.pcm(v) + 0.0 for v in
                           (t["leakage"], t["absorption"], t["removal"], ex,
                            lu, ex + lu, te, ex + te)])
    return rows


def main():
    frac, pa, ta, vol, f, pb, tb = solve()
    beta = R("hrr.beta_eff")
    r = Report()
    for title, p, t in [(f"(a) trap water density -{100 * frac:.0f} %", pa, ta),
                        (f"(b) capsule displacing {vol:g} cm3 at P1", pb, tb)]:
        r.line(title)
        r.kv("exact drho", model.pcm(p["exact"]), ".2f", "pcm")
        r.kv("first order", model.pcm(p["first"]), ".2f", "pcm")
        r.kv("exact, cents (ANL LEU beta)", 100 * p["exact"] / beta, ".2f")
        r.table(["first-order term", "pcm"],
                [[{"removal": "transfer"}.get(k, k), model.pcm(v) + 0.0]
                 for k, v in t.items()], ["s", ".2f"])
        r.kv("sum of the terms", model.pcm(sum(t.values())), ".2f", "pcm")
        r.line()
    r.kv("smeared density drop in (b)", f, ".4f")
    r.line()
    r.line(f"(c) empty capsule of {vol:g} cm3 at each site, pcm: first-order terms,")
    r.line("    exact, and the sum with the absorption of a target (Te: thermal only)")
    r.table(["site", "leak.", "absorb", "transf", "empty", "Lu", "Lu+cap", "Te",
             "Te+cap"], sites(), ["s"] + [".2f"] * 8)
    mesh = hrr_solution()["mesh"]
    w = mesh.mats[mesh.tags["index"]["water"]]
    r.kv("water constants D1, D2", f"{w.D[0]:.4f}, {w.D[1]:.5f}", "", "cm")
    r.kv("water constants Sa1, Sa2, S12",
         f"{w.sa[0]:.3e}, {w.sa[1]:.4e}, {w.s[0][1]:.4e}", "", "1/cm")
    r.kv("mean free path 3 D2 in water", 3 * w.D[1], ".2f", "cm")
    r.save("companion/ch11/expected/we8_displacement.txt")


if __name__ == "__main__":
    main()
