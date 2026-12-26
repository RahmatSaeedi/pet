r"""Worked examples 60-1 ... 60-5: numbers of the text, written to expected/weN.txt.  The inputs an example states itself
are teaching values of that example only.  Raw strings only."""
import math

import common as c
import fastday as f
import model as m
import puzzle as z

ND, SEED = int(c.PUZ["long_days"]), int(c.DES["seed"])
P0 = c.base_params()
R_ = c.REL

if __name__ == "__main__":
    # ---- 1: one scanner, other times
    r = c.Report()
    P = c.base_params(n_scanners=1, acq=15.0, overhead=25.0, clean=10.0)
    P["interval"] = 40.0
    P["n_per_scanner"] = int(480 * 0.85 // 40)
    a = 90 / 40
    r.kv("slots per day", P["n_per_scanner"], "d")
    r.kv("mean rooms", a, ".3f")
    r.kv("rooms of the timetable", z.plan_rooms(P), "d")
    for k in (3, 4, 5):
        s = f.summary(P, k, ND, SEED)
        r.kv(f"{k} rooms: waiting per day, share of days %", f"{s['n']:.3f} +- {s['se']:.3f}, {100 * s['days']:.1f}")
        r.kv(f"{k} rooms: B, C", f"{m.erlang_b(a, k):.4f}, {m.erlang_c(a, k):.4f}")
    r.kv("days per row", ND, "d")
    c.save(r, "we1")

    # ---- 2: published scatter
    r = c.Report()
    r.kv("lognormal s for 9 % above 1.4 x mean", f.MAYO_S, ".4f")
    r.kv("coefficient of variation", math.sqrt(math.exp(f.MAYO_S ** 2) - 1), ".4f")
    r.table(["rooms", "ours", "clinic", "centre", "both", "se both", "c acq", "b acq"],
            [[k] + [f.summary(P0, k, ND, SEED, fm)["n"] for fm in ("", "clinic", "mayo", "both")] + [f.summary(P0, k, ND, SEED, "both")["se"]]
             + [f.summary(P0, k, ND, SEED, fm)["n"] for fm in ("mayoacq", "bothacq")] for k in (4, 5, 6, 7)],
            ["d", ".2f", ".3f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line("c acq: scatter of the centre on the 20 min acquisition only; b acq: + clinic")
    r.kv("days per value", ND, "d")
    d = f.days(P0, 6, ND, SEED, "clinic")
    late = d["late"][d["came"]]
    r.kv("clinic form: share late, mean of the late", f"{100 * (late > 1e-9).mean():.2f} %, {late[late > 1e-9].mean():.2f} min")
    d = f.days(P0, 6, ND, SEED, "mayo")
    r.kv("centre form: share above 1.4 x 45 min", 100 * (d["dur"] > 63).mean(), ".2f", "%")
    c.save(r, "we2")

    # ---- 3: areas
    r = c.Report()
    ps, sh, cf = c.AF["per_scanner_rooms"], c.AF["extra_scanner_shared"], c.AF["circulation"]
    for ns, k in ((2, 4), (2, 5), (2, 6), (3, 7), (3, 8), (3, 9)):
        n = m.net_area(c.AREAS, k, ns, ps, sh)
        r.kv(f"{ns} scanners, {k} rooms: net, gross", f"{n:.1f}, {m.gross_area(n, cf):.1f}", unit="m2")
    c.save(r, "we3")

    # ---- 4: staff with three scanners
    r = c.Report()
    S = c.STF
    con = S["tasks_min_per_patient"]["console_slot"]
    direct = sum(S["tasks_min_per_patient"].values()) - con
    fixed = sum(S["daily_fixed_min"].values())
    rows = []
    for lab, ns, cn in (("2 scanners", 2, con), ("3 scanners", 3, con), ("3, one console for two", 3, con * 2 / 3)):
        pts = ns * P0["n_per_scanner"] * (1 - c.CANCEL)
        h = (pts * (direct + cn) + fixed) / 60
        seats, ppl = m.fte_required(h, S["shift_h"], S["productive_fraction"], S["operating_days"], S["working_days_per_fte"], S["extra_absence"])
        rows.append([lab, pts, h, seats, ppl])
    r.table(["case", "pat/d", "h/d", "at work", "employed"], rows, ["s", ".2f", ".2f", ".3f", ".3f"])
    c.save(r, "we4")

    # ---- 5: maintenance
    r = c.Report()
    ab = R_["overtime_h"] * 60 / P0["interval"]
    rows = []
    for nm, fa, mt, pn in (("run to failure", R_["failures_per_year"] * R_["rtf_failure_factor"], R_["mttr_days"], 0.0),
                           ("planned", R_["failures_per_year"], R_["mttr_days"], R_["pm_per_year"]),
                           ("contract", R_["failures_per_year"], R_["mttr_days"] * R_["contract_mttr_factor"], R_["pm_per_year"])):
        A = m.avail_renewal(fa, mt, pn, R_["pm_days"])
        p = m.k_of_n(A, 2)
        rows.append([nm, fa, mt, A, 365 * p[1], 365 * p[0], 250 * (p[1] * (9 - ab) + p[0] * 18)])
    r.table(["case", "fail/a", "repair", "A", "one down d/a", "both d/a", "lost/a"], rows, ["s", ".1f", ".2f", ".4f", ".1f", ".2f", ".1f"])
    r.kv("saved by the faster repair", rows[1][6] - rows[2][6], ".1f")
    r.kv("saved by the planned windows", rows[0][6] - rows[1][6], ".1f")
    c.save(r, "we5")
