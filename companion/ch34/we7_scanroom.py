"""WE 34-7 (D): scan-room wall versus uptake-room wall (extra example).
Output: expected/we7_scanroom.txt"""
from __future__ import annotations

import common as c
from common import Report, m
import l_source as src
import l_suite as ls


def main():
    up = c.UP
    rep = Report()
    rep.line("WE 34-7: scan room, one patient per 45 min slot")
    per_scan = c.GAMMA * c.A_FDG * c.FB * (
        (m.decay_factor(up["uptake_min"] + up["setup_min"])
         - m.decay_factor(up["uptake_min"] + up["setup_min"] + up["scan_min"]))
        / m.lam_per_min() / 60.0)
    rep.kv("scan dose per visit at 1 m (uSv)", per_scan, ".3f")
    visits = up["patients_per_scanner_day"] * up["days_per_year"]
    d1 = per_scan * visits / 1000.0
    rep.kv("visits per scan room per year", visits, ".0f")
    rep.kv("D1 (mSv/a)", d1, ".3f")
    rep.line("d(m)   goal   B       Pb mm: MC   TG-108")
    for d in (2.0, 3.0, 4.0):
        for p in (c.P_B,):
            b = m.b_required(p, d, 1.0, 1.0, d1)
            if b >= 1:
                rep.line(f"{d:4.1f} {p:6.2f} {b:7.3f}  no barrier needed")
            else:
                rep.line(f"{d:4.1f} {p:6.2f} {b:7.4f} {c.mc_x(b, 'Pb') * 10:11.2f} "
                         f"{c.archer_x(b, 'Pb') * 10:8.2f}")
    rep.line()
    rep.kv("a scan room D1 / one uptake room D1", d1 / ls.annual_unshielded_mSv(750), ".3f")
    rep.kv("without the 10 min setup gap: scan D1 (mSv/a)",
           c.GAMMA * c.A_FDG * c.FB * (m.decay_factor(60) - m.decay_factor(80))
           / m.lam_per_min() / 60.0 * visits / 1000.0, ".3f")
    rep.save("companion/ch34/expected/we7_scanroom.txt")


if __name__ == "__main__":
    main()
