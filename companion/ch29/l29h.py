"""Lesson 14 (the rule swept), the closing comparison, worked example 12."""
from __future__ import annotations

import c29 as c
import l29c as C
import l29d as D
import l29f as F
import l29g as G
import setup29 as s
from setup29 import Report, m


def sweep() -> dict:
    """One criterion moved at a time around (0.10, 0.80)."""
    out = {}
    for el in ("Ni", "Zn", "Y"):
        base = None
        p2 = c.CH[el]["p2n"][2]
        for mm, f in ((0.10, 0.80), (0.05, 0.80), (0.20, 0.80), (0.10, 0.70),
                      (0.10, 0.90)):
            w = s.windows(m_max=mm, share=f, rnd=2)[el]
            x = D.case(el, w)
            rt = G.target_mass_mg(el, w)["rt"]
            row = [w[0], w[1], x["Y"], rt, x["rates"][p2] / x["Y"]]
            base = base or row
            out[(el, mm, f)] = row + [row[2] / base[2], row[3] / base[3]]
    return out


def compare() -> list:
    """One line per target: name, band, share of beam power that stays in
    the target material, EOB GBq, W on the target, W/cm2 mean, thickness."""
    rows = []
    q = C.liquid()
    w = C.wall()
    et = s.e_target()
    rows.append(["F-18 water", et, 3.0, s.I_F18, q["EOB 50 uA"], w["P"],
                 w["P"] / C.A_WALL, q["stop depth 17.26->3 mm"],
                 G.target_mass_mg("Y")["rt"] * 0 + m.rho_t(et, 3, "water")
                 * 1e3])
    g = C.gas()
    rows.append(["C-11 gas", et, 4.0, 30.0, g["EOB hot 30 uA 20 min GBq"],
                 30 * et, 0.0, 200.0, g["rho_t cold g/cm2"] * 1e3])
    for el in ("Ni", "Zn", "Y"):
        z = F.zn_case(el=el)
        rows.append([el, z["ei"], z["eo"], z["i"], D.case(el)["EOB"],
                     z["P_tot"], z["P_tot"] / z["foot"] / 1e4,
                     z["path_mm"], z["rt"] * 1e3])
    return rows


def we12() -> None:
    """Ceiling of the Ga-68 share when Zn-68 is not pure: only the channel
    ratio counts, not current or time."""
    r = Report()
    w = s.windows()["Zn"]
    for th in (0.95, 0.98, 0.99, 0.999, 1.0):
        mix = m.M3.mixture("Zn-68", th, m.ZN_ISO) if th < 1 else {"Zn-68": 1.0}
        x = D.case("Zn", w, theta=mix)
        x0 = D.case("Zn", w, theta=mix, wait=0.0)
        r.line(f"enrichment {th}: EOB {x0['el']:.5f}, 3 h "
               f"{x['el']:.5f}, Ga-66 {x['R'].get('Ga-66', 0):.2e}, Ga-67 "
               f"{x['R']['Ga-67']:.2e}")
    x = D.case("Zn", (12.1, 7.8))
    r.line(f"below threshold, 12.1->7.8: el {x['el']:.5f}  "
           f"R66 {x['R']['Ga-66']:.2e} R67 {x['R']['Ga-67']:.2e} EOB "
           f"{x['EOB']:.1f}")
    r.save("companion/ch29/expected/we12.txt")


if __name__ == "__main__":
    r = Report()
    r.table(["target m f", "E_in", "E_out", "Y", "mg/cm2", "atoms", "Y/b",
             "m/b"], [[f"{k[0]} {k[1]} {k[2]}"] + v for k, v in
                      sweep().items()],
            ["s", ".2f", ".2f", ".3e", ".1f", ".2e", ".3f", ".3f"])
    r.save("companion/ch29/expected/l_sweep.txt")
    r = Report()
    r.table(["target", "in", "out", "uA", "GBq", "W", "W/cm2", "mm",
             "mg/cm2"], compare(),
            ["s", ".2f", ".2f", "g", ".1f", ".0f", ".1f", ".3f", ".0f"])
    r.save("companion/ch29/expected/l_compare.txt")
    we12()
