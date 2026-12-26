r"""The puzzle of Chapter 61: a van comes late with six doses for one hospital.  What saves most appointments?

Rules (all printed in the opening of the chapter): every patient gets the full dose at injection; the first injection is `prep` minutes after
the vial has come, one more every `gap` minutes; if the vial comes late, all appointments slide by the same delay; when the vial no longer
holds a full dose, the patients who are left lose their appointment.  Nothing is lost in needles or vials.
Plans: exact (filled for the timetable); more (Sara: more activity, same hour of leaving); early (Negar: leaves `margin` earlier, filled for
the same hours of injection); two (the manager: two vans at the same hour, half of the exact activity in each, drawn from either vial).
`more` and `early` hold the SAME activity when they leave.
Joined plan (found in the answer): two vans; the first vial holds only the doses of the first half of the patients and leaves `lead` minutes
earlier, the second vial holds the others and leaves at the planned hour.
Raw strings only.  Run from the project root: python -X utf8 companion/ch61/puzzle.py"""
import itertools
import math

import numpy as np

import common as c
import model as m

LATE = c.A("late")
B = c.HOSP["h_b"]
ROAD, N = float(B[1]), int(B[2])
PREP, GAP = float(c.HOSP_FIRST), float(c.HOSP_SLOT)
DOSE = float(c.C43["dose_activity_MBq_at_injection"])
T = c.T_F_MIN
BASE = dict(road=ROAD, prep=PREP, gap=GAP, n=N, dose=DOSE, T=T, margin=float(LATE["margin_min"]), lead=30.0)


def need(q):
    """Activity (MBq) at the planned hour of leaving that serves all n patients with no delay."""
    return sum(q["dose"] * 2 ** ((q["road"] + q["prep"] + q["gap"] * k) / q["T"]) for k in range(q["n"]))


def served_one(A_leave, leave, delay, q):
    """One vial, A_leave MBq at minute `leave` (0 = planned hour).  Returns (patients served, minutes each of them waits past the timetable)."""
    ready = max(leave + q["road"] + delay + q["prep"], q["road"] + q["prep"])
    slide = ready - q["road"] - q["prep"]
    A, k = A_leave, 0
    t_prev = leave
    while k < q["n"]:
        t = ready + k * q["gap"]
        A *= 2 ** (-(t - t_prev) / q["T"])
        t_prev = t
        if A < q["dose"] * (1 - 1e-9):
            break
        A -= q["dose"]
        k += 1
    return k, slide


def served_two(A_each, d1, d2, q, leave=0.0):
    """Two vials, both leave at the same minute; a dose may be drawn from either vial or from both.  If what is there does not hold a dose,
    the next patient waits for the second vial.  Returns (served, summed waiting minutes)."""
    ready = sorted(max(leave + q["road"] + d + q["prep"], q["road"] + q["prep"]) for d in (d1, d2))
    vials = [[r, A_each] for r in ready]
    t = ready[0]
    k, wait, used = 0, 0.0, 0.0                      # used: activity drawn, carried back to minute `leave`
    dec = lambda tt: 2 ** (-(tt - leave) / q["T"])
    while k < q["n"]:
        here = sum(1 for r, _ in vials if r <= t + 1e-9)
        A = (here * A_each - used) * dec(t)
        if A < q["dose"] * (1 - 1e-9):
            if here == 1:
                t = max(t, ready[1])
                here = 2
                continue
            break
        used += q["dose"] / dec(t)
        wait += t - (q["road"] + q["prep"] + k * q["gap"])
        k += 1
        t += q["gap"]
    return k, wait


def joined(q):
    """(patients of the first vial, activity of the first vial when it leaves `lead` minutes early, activity of the second at the planned hour)."""
    j = (q["n"] + 1) // 2
    due = [q["dose"] * 2 ** ((q["road"] + q["prep"] + q["gap"] * k) / q["T"]) for k in range(q["n"])]
    return j, sum(due[:j]) * 2 ** (q["lead"] / q["T"]), sum(due[j:])


def served_joined(d1, d2, q):
    """The joined plan: vial 1 leaves `lead` minutes early with delay d1, vial 2 at the planned hour with delay d2.  Same rules as served_two."""
    j, A1, A2 = joined(q)
    first = q["road"] + q["prep"]
    B = [A1 * 2 ** (-q["lead"] / q["T"]), A2]          # both carried to the planned hour of leaving
    rdy = [max(first - q["lead"] + d1, first), max(first + d2, first)]
    t, k, wait, used = min(rdy), 0, 0.0, 0.0
    while k < q["n"]:
        dec = 2 ** (-t / q["T"])
        A = (sum(b for b, r in zip(B, rdy) if r <= t + 1e-9) - used) * dec
        if A < q["dose"] * (1 - 1e-9):
            if max(rdy) > t + 1e-9:
                t = max(rdy)
                continue
            break
        used += q["dose"] / dec
        wait += t - (first + k * q["gap"])
        k += 1
        t += q["gap"]
    return k, wait


def lost_fixed(A_leave, leave, delay, q):
    """Appointments lost when the clinic does NOT move them: whoever's hour has passed is lost, the others are served while a dose is left."""
    ready = leave + q["road"] + delay + q["prep"]
    used, k = 0.0, 0
    for i in range(q["n"]):
        t = q["road"] + q["prep"] + i * q["gap"]
        if t < ready - 1e-9:
            continue
        dec = 2 ** (-(t - leave) / q["T"])
        if (A_leave - used) * dec >= q["dose"] * (1 - 1e-9):
            used += q["dose"] / dec
            k += 1
    return q["n"] - k


def table(q, delays, days, both_same=0.0):
    """Lost appointments and waited patient-minutes per 100 days, for every plan.  `both_same` (beta) is the share of ALL days on which one cause
    sets the state of both vans: both on time, or both with one delay."""
    A0 = need(q)
    f = 2 ** (q["margin"] / q["T"])
    p = [x / sum(days) for x in days]
    out = {}
    for nm, A, lv in (("exact", A0, 0.0), ("more", A0 * f, 0.0), ("early", A0 * f, -q["margin"])):
        L = W = 0.0
        for d, w in zip(delays, p):
            k, s = served_one(A, lv, d, q)
            L += w * (q["n"] - k)
            W += w * k * s
        out[nm] = (100 * L, 100 * W)
    plans = {"two": lambda a, b: served_two(A0 / 2, a, b, q)}
    if "lead" in q:
        plans["joined"] = lambda a, b: served_joined(a, b, q)
    for nm, serve in plans.items():
        L = W = 0.0
        for (d1, w1), (d2, w2) in itertools.product(zip(delays, p), repeat=2):
            k, w = serve(d1, d2)
            L += (1 - both_same) * w1 * w2 * (q["n"] - k)
            W += (1 - both_same) * w1 * w2 * w
        for d, w in zip(delays, p):
            k, s = serve(d, d)
            L += both_same * w * (q["n"] - k)
            W += both_same * w * s
        out[nm] = (100 * L, 100 * W)
    return out


def thresholds(q, extra=0.0):
    """Delay (min) beyond which 1, 2, ... appointments are lost, for a vial filled exactly (plus `extra` minutes of margin)."""
    x = 2 ** (q["gap"] / q["T"])
    S = [sum(x ** i for i in range(k)) for k in range(q["n"] + 1)]
    return [q["T"] * math.log2(S[q["n"]] / S[k]) + extra for k in range(q["n"], 0, -1)]


if __name__ == "__main__":
    r = c.Report()
    q = BASE
    D, W = LATE["delay_min"], LATE["trips_per_100"]
    A0 = need(q)
    f = 2 ** (q["margin"] / q["T"])
    r.line("The puzzle: one van, six patients, late")
    r.kv("half-life of F-18", T, ".2f", "min")
    r.kv("activity when leaving, filled exactly", A0, ".1f", "MBq")
    r.kv("the same with the margin", A0 * f, ".1f", "MBq")
    r.kv("factor of the margin", f, ".4f")
    r.kv("lost appointments begin at delays of", ", ".join(f"{t:.1f}" for t in thresholds(q)), "", "min")
    for d in D:
        a, b, e = served_one(A0, 0, d, q), served_one(A0 * f, 0, d, q), served_one(A0 * f, -q["margin"], d, q)
        r.kv(f"delay {d:.0f}: served and slide, exact / more / early", f"{a[0]} {a[1]:.0f} / {b[0]} {b[1]:.0f} / {e[0]} {e[1]:.0f}", "", "")
    V = {"A0": A0, "f": f, "thr": thresholds(q)}
    for bs in (0.0, 0.1, 0.25, 0.5, 1.0):
        t = table(q, D, W, bs)
        V[f"base_{bs}"] = t
        r.kv(f"per 100 days, share of days with a common cause {bs}", "  ".join(f"{k} {v[0]:.2f} ({v[1]:.0f})" for k, v in t.items()), "", "")
    r.line("each: lost appointments (patient-minutes waited)")
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        t = table(q, D, W, mid)
        lo, hi = (mid, hi) if t["two"][0] < t["early"][0] else (lo, mid)
    V["break_even_common"] = lo
    r.kv("share of days with a common cause at which two vans only equal the margin", lo, ".3f")
    mg = {}
    for mm in (0, 5, 7.5, 10, 15, 20, 30, 40, 60):
        t = table(dict(q, margin=float(mm)), D, W)
        mg[mm] = (t["early"][0], t["early"][1], t["more"][1], 2 ** (mm / T))
        r.kv(f"margin {mm:g} min: lost; waited early / more; factor", f"{t['early'][0]:.1f}; {t['early'][1]:.0f} / {t['more'][1]:.0f}; {2 ** (mm / T):.3f}", "", "")
    V["margin"] = mg
    r.line("the joined plan: first vial for three patients leaves earlier in its own van")
    V["joined"] = {}
    for ld in (10, 20, 30, 40):
        qq = dict(q, lead=float(ld))
        _, a1, a2 = joined(qq)
        ti, ts = table(qq, D, W, 0.0)["joined"], table(qq, D, W, 1.0)["joined"]
        V["joined"][str(ld)] = dict(a1=a1, a2=a2, extra=(a1 + a2) / A0 - 1, independent=ti, same=ts)
        r.kv(f"{ld} min earlier: activity of the two; extra", f"{a1:.0f} + {a2:.0f} = {a1 + a2:.0f} MBq; {100 * ((a1 + a2) / A0 - 1):.1f} %", "", "")
        r.kv("   lost (waited): independent; same delay", f"{ti[0]:.2f} ({ti[1]:.0f}); {ts[0]:.2f} ({ts[1]:.0f})", "", "")
    fx = {nm: sum(w * lost_fixed(A, lv, d, q) for d, w in zip(D, W)) for nm, A, lv in (("exact", A0, 0.0), ("more", A0 * f, 0.0), ("early", A0 * f, -q["margin"]))}
    V["fixed"] = fx
    r.kv("clinic does not move appointments: exact, more, early", ", ".join(f"{v:.0f}" for v in fx.values()), "", "")
    pl = 1 - W[0] / sum(W)
    be = V["break_even_common"]
    V["common_days"] = 100 * be * pl
    V["other_late"] = be + (1 - be) * pl
    r.kv("at that share: days in 100 with both late from one cause", 100 * be * pl, ".1f")
    r.kv("when one is late, the other too: independent; at that share", f"{pl:.2f}; {V['other_late']:.2f}", "", "")
    r.kv("least margin for 15 lost (60 min less the second threshold)", 60 - V["thr"][1], ".1f", "min")
    r.save(c.out("puzzle"))
    c.save_values("puzzle", V)
