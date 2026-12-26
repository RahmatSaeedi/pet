"""WE 34-9 (G): the design-basis record of the uptake-room wall: every input,
its value, its tag and its owner. Output: expected/we9_record.txt"""
from __future__ import annotations

import common as c
from common import Report, m
import l_suite as ls


def rows():
    d1 = ls.annual_unshielded_mSv(ls.visits(2))
    return [
        ("goal P (zone b)", f"{c.P_B:g} mSv/a", "c", "jurisdiction register"),
        ("occupancy T", "1", "c", "jurisdiction / client"),
        ("use factor U", "1", "c", "method (isotropic)"),
        ("distance d", f"{c.GEO['d_wall_m']} m", "c", "architect (layout)"),
        ("Gamma F-18", f"{c.GAMMA:.4f}", "m", "Ch 32 (gammaK.F-18)"),
        ("activity", f"{c.A_FDG:.0f} MBq", "c", "Ch 2 (A-008)"),
        ("uptake time", f"{c.UP['uptake_min']:.0f} min", "b", "EANM (Ch 2)"),
        ("body factor f_b", f"{c.FB}", "b", "TG-108, quoted (Ch 32)"),
        ("visits per room", f"{ls.visits(2):.0f} /a", "m", "Ch 1-2 capacity"),
        ("D1", f"{d1:.3f} mSv/a", "m", "this chapter"),
        ("B required", f"{m.b_required(c.P_B, 2.5, 1, 1, d1):.4f}", "m", "this chapter"),
        ("mu Pb, concrete", f"{m.mu_lin('Pb'):.3f}, {m.mu_lin('concrete'):.4f}", "m", "NIST table (a), interpolated"),
        ("transmission curve", "MC curve", "m", "this chapter; TG-108 beside"),
    ]


def main():
    rep = Report()
    rep.line("WE 34-9: design-basis record, uptake-room wall")
    rep.table(["input", "value", "tag", "owner"],
              [list(r) for r in rows()], ["", "", "", ""], [18, 14, 3, 26])
    rep.save("companion/ch34/expected/we9_record.txt")


if __name__ == "__main__":
    main()
