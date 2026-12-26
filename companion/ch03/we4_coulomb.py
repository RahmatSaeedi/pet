"""WE 3-4 (A): Coulomb barrier for p + Ni-64 and p + Y-89, with the
radius constant r0 from Krane (1.2 and 1.25 fm) and the touching-sphere
value of IAEA TRS-468 (1.6 fm); compared with the (p,n) thresholds and
with the s-wave penetration factor exp(-2 pi eta).

Also writes the plot data of the barrier against Z (lesson figure).
Outputs: expected/we4_coulomb.txt, diagrams/data/ch03-coulomb.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, write_csv, R

R0 = [data.reg("nuclear_models.r0_charge_fm"),
      data.reg("nuclear_models.r0_charge_high_fm"),
      data.reg("nuclear_models.r0_touching_fm")]
TARGETS = [("Ni-64", R("Ni-64", "p", ["n"], "Cu-64")),
           ("Y-89", R("Y-89", "p", ["n"], "Zr-89"))]


# [start: solve]
def barrier(proj: str, target: str, r0: float) -> tuple[float, float]:
    """(V_C in the CM system, the lab energy that reaches it), MeV."""
    z1, a1 = model.za(proj)
    z2, a2 = model.za(target)
    v = model.coulomb_barrier(z1, a1, z2, a2, r0)
    m_a, m_x = model.mass_mev(proj), model.mass_mev(target)
    return v, model.barrier_lab(v, m_a, m_x)


def penetration(proj: str, target: str, t_lab: float,
                r0: float) -> tuple[float, float]:
    """(WKB s-wave penetration, its low-energy limit exp(-2 pi eta))."""
    z1, _ = model.za(proj)
    z2, _ = model.za(target)
    m_a, m_x = model.mass_mev(proj), model.mass_mev(target)
    mu = m_a * m_x / (m_a + m_x)
    t_cm = model.e_cm(t_lab, m_a, m_x)
    v_c = barrier(proj, target, r0)[0]
    return (model.wkb_penetration(z1, z2, t_cm, mu, v_c),
            model.gamow_factor(z1, z2, t_cm, mu))
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Coulomb barrier of a proton on Ni-64 and Y-89 (MeV)")
    r.line()
    rows = []
    for tgt, _ in TARGETS:
        for r0 in R0:
            v, lab = barrier("p", tgt, r0)
            rows.append([f"p + {tgt}", r0, v, lab])
    r.table(["system", "r0 fm", "V_C cm", "V_C lab"], rows,
            ["s", ".2f", ".3f", ".3f"])
    r.line()
    r.line("(p,n) threshold vs barrier (r0 = 1.2 fm), lab MeV")
    rows = []
    for tgt, rx in TARGETS:
        th = model.reaction_threshold(rx)
        lab = barrier("p", tgt, R0[0])[1]
        rows.append([rx.label(), th, lab, lab / th])
    r.table(["reaction", "T_th", "V_C lab", "barrier/thr"], rows,
            ["s", ".3f", ".3f", ".2f"])
    r.line()
    r.line("s-wave penetration at lab energy E (r0 = 1.2 fm): WKB through")
    r.line("the barrier, and its low-energy limit exp(-2 pi eta)")
    rows = []
    for tgt, rx in TARGETS:
        th = model.reaction_threshold(rx)
        for e in (round(th + 0.5, 1), 5.0, 6.0, 8.0, 12.0):
            p_wkb, p_lim = penetration("p", tgt, e, R0[0])
            rows.append([f"p + {tgt}", e, p_wkb, p_lim])
    r.table(["system", "E MeV", "WKB", "exp(-2 pi eta)"], rows,
            ["s", ".1f", ".3e", ".3e"])
    r.line()
    v12 = barrier("p", "Y-89", R0[0])[0]
    v16 = barrier("p", "Y-89", R0[2])[0]
    r.kv("Y-89 barrier, r0 1.6 vs 1.2", v16 / v12, ".3f", "(ratio)")
    r.line()
    r.line("p + Ni-64 at 3 MeV lab (r0 = 1.2 fm): barrier geometry")
    m_a, m_x = model.mass_mev("p"), model.mass_mev("Ni-64")
    mu = m_a * m_x / (m_a + m_x)
    t_cm = model.e_cm(3.0, m_a, m_x)
    rad = R0[0] * (1.0 + 64 ** (1 / 3))
    r_b = model.E2 * 28 / t_cm
    r.kv("contact radius R", rad, ".2f", "fm")
    r.kv("outer turning point r_b", r_b, ".2f", "fm")
    r.kv("forbidden width r_b - R", r_b - rad, ".2f", "fm")
    r.kv("r_b / R", r_b / rad, ".2f")
    for ell in (1, 2):
        v_l = ell * (ell + 1) * model.HBARC ** 2 / (2.0 * mu * rad ** 2)
        r.kv(f"centrifugal term at R, l = {ell}", v_l, ".3f", "MeV")
    r.save("companion/ch03/expected/we4_coulomb.txt")
    write_csv("diagrams/data/ch03-coulomb-points.csv", ["Z", "V"],
              [[model.za(t)[0], barrier("p", t, R0[0])[0]]
               for t, _ in TARGETS])

    # barrier against target Z for p, d, alpha on the line of stability
    sem = model.semf_from_register()
    pts = []
    for z in range(3, 84):
        a = None
        for aa in range(2 * z - 2, 3 * z + 2):        # A with Zmin nearest z
            if abs(sem.z_min(aa) - z) < 0.5:
                a = aa
                break
        if a is None:
            continue
        row = [z, a]
        for proj, (zp, ap) in (("p", (1, 1)), ("d", (1, 2)),
                               ("a", (2, 4))):
            for r0 in (R0[0], R0[2]):
                row.append(model.coulomb_barrier(zp, ap, z, a, r0))
        pts.append(row)
    write_csv("diagrams/data/ch03-coulomb.csv",
              ["Z", "A", "p12", "p16", "d12", "d16", "a12", "a16"], pts)


if __name__ == "__main__":
    main()
