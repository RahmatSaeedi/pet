"""Lesson j5: the patient as a moving source, stage by stage (uptake room,
walk, scan room, walk back, toilet). One ledger at a 1 m reference distance and
the number of visits each stage sees per year. Output: expected/l_chain.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


def window_dose_uSv(a0, t1_min, t2_min, d_m):
    """Gamma f_b A(t) integrated between t1 and t2 (min after injection), uSv at d."""
    lam = m.lam_per_min() * 60.0                       # 1/h
    integral = (math.exp(-lam * t1_min / 60) - math.exp(-lam * t2_min / 60)) / lam
    return c.GAMMA * c.FB * a0 * integral / d_m ** 2


def main():
    up, tr, body = c.UP, c.r("transport"), c.BODY
    a0 = c.A_FDG
    tu, ts, tp = up["uptake_min"], up["setup_min"], up["scan_min"]
    v, dc = tr["speed_m_s"], tr["d_corridor_m"]
    visits_room = up["patients_per_scanner_day"] * up["days_per_year"] * up["scanners_now"] \
        / up["rooms"]
    visits_all = up["patients_per_scanner_day"] * up["days_per_year"] * up["scanners_now"]
    rep = Report()
    rep.line("Lesson j5: the patient chain, stage by stage")
    rows = []
    rows.append(("uptake room", "room neighbour", visits_room,
                 window_dose_uSv(a0, 0, tu, 1.0)))
    a1 = a0 * m.decay_factor(tu)
    walk1 = m.pass_dose_uSv(c.GAMMA, a1, v, dc, c.FB)
    rows.append(("walk to scanner", "corridor", visits_all, walk1))
    rows.append(("set-up and scan", "scan-room neighbour", visits_all / up["scanners_now"],
                 window_dose_uSv(a0, tu + ts, tu + ts + tp, 1.0)))
    a2 = a0 * m.decay_factor(tu + ts + tp)
    walk2 = m.pass_dose_uSv(c.GAMMA, a2, v, dc, c.FB)
    rows.append(("walk back", "corridor", visits_all, walk2))
    t_wc = tu + ts + tp + 10.0
    wc = window_dose_uSv(a0, t_wc, t_wc + 3.0, 1.0) * body["bladder_void"]
    rows.append(("toilet, 3 min", "toilet neighbour", visits_all, wc))
    rep.line(f"A0 {a0:.0f} MBq, injection at t = 0; visits per year as seen by each")
    rep.line("stage            sees              visits/a  uSv/visit  mSv/a at 1 m")
    for name, who, n, d in rows:
        ann = d * n / 1000.0
        rep.line(f"{name:16s} {who:19s} {n:6.0f} {d:10.4f} {ann:10.3f}")
    rep.line()
    per_visit = sum(r[3] for r in rows)
    rep.kv("sum of the per-visit entries at 1 m (uSv)", per_visit, ".3f")
    rep.kv("uptake room share of that sum", rows[0][3] / per_visit, ".3f")
    rep.kv("walks (both ways) share of that sum", (rows[1][3] + rows[3][3]) / per_visit, ".5f")
    rep.kv("walks, per year, corridor person at 1 m (mSv/a)",
           (rows[1][3] + rows[3][3]) * visits_all / 1000.0, ".3f")
    rep.kv("uptake room, per year, one room, at 1 m (mSv/a)",
           rows[0][3] * visits_room / 1000.0, ".3f")
    rep.kv("walks: patients seen / uptake-room patients seen", visits_all / visits_room, ".1f")
    rep.line()
    rep.line("Where the activity is at each stage (MBq)")
    for name, t in (("injection", 0), ("end of uptake", tu), ("start of scan", tu + ts),
                    ("end of scan", tu + ts + tp), ("toilet", t_wc)):
        rep.line(f"{name:16s} t={t:5.0f} min  A={a0 * m.decay_factor(t):7.1f}")
    rep.save("companion/ch34/expected/l_chain.txt")


if __name__ == "__main__":
    main()
