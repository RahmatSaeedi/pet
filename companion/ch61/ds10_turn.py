r"""DS-X, tasks 3 and 4: what changes the answer, and the price of ten minutes in advance.

Not tested, because it cannot fail: after the end of bombardment the factor does not depend on the place; a new division never loses more
than filled vials do.  Tested: from which delay on both lose the same number (the first tie), and the rules of the studio one by one.
Run from the project root:  python -X utf8 companion/ch61/ds10_turn.py"""
import functools
import json
import math
import os

import numpy as np

import common as c
import ds10_day as d
import puzzle

T, BASE, CH, DL = d.T, d.BASE, d.CH, d.DL
STEP = 0.1


def pair(q):
    f = d.factor(q["D"], q["T"])
    return d.lost_anew(q, f), sum(d.lost_by_vial(q, f))


def steps(to=CH["sweep_to_min"]):
    """[(from, lost with a new division, lost with filled vials)], one entry per change, in steps of 0.1 min."""
    out = []
    for i in range(round(to / STEP) + 1):
        x = pair(dict(BASE, D=i * STEP))
        if not out or x != out[-1][1:]:
            out.append((i * STEP, *x))
    return out


def first_tie(q, to=240.0, step=0.5):
    """Shortest delay (min) with which a new division loses as many as filled vials do; `to` if there is none below it."""
    for i in range(1, round(to / step) + 1):
        a, b = pair(dict(q, D=i * step))
        if a == b:
            return i * step
    return to


def changed(k, x):
    q = dict(BASE)
    if k == "road":
        q["hosp"] = [(r * x, n) for r, n in BASE["hosp"]]
    elif k == "patients":
        q["hosp"] = [(r, max(1, round(n * x))) for r, n in BASE["hosp"]]
    else:
        q[k] = BASE[k] * x
    return q


INPUTS = ("road", "patients", "gap", "prep", "T")


@functools.lru_cache(None)
def ties():
    """{(input, factor): first tie}: one input of the day at a time."""
    return {(k, 1 + s * f): first_tie(changed(k, 1 + s * f), step=STEP) for k in INPUTS for f in CH["fractions"] for s in (-1, 1)}


@functools.lru_cache(None)
def together(n=1000):
    """All inputs at once, each road and each number of patients by itself: {fraction: (smallest, 5th percentile, median) of the first tie}."""
    out = {}
    for f in CH["fractions"]:
        rng = np.random.default_rng(CH["seed"])
        u = lambda: rng.uniform(1 - f, 1 + f)                                     # noqa: E731
        v = [first_tie(dict(BASE, hosp=[(r * u(), max(1, round(k * u()))) for r, k in BASE["hosp"]], gap=BASE["gap"] * u(), prep=BASE["prep"] * u(),
                            T=BASE["T"] * u())) for _ in range(n)]
        out[f] = (min(v), float(np.percentile(v, 5)), float(np.median(v)), sum(x > 25 for x in v) / n)
    return out


@functools.lru_cache(None)
def invented_days(lo, hi):
    """Share of invented days (2 to 4 vials) with fewer appointments lost before filling than after it, for a delay between lo and hi."""
    rng, z = np.random.default_rng(CH["seed"]), CH["days"]
    n = win = 0
    for _ in range(CH["draws"]):
        k = rng.integers(z["vials"][0], z["vials"][1] + 1)
        q = dict(BASE, hosp=[(rng.uniform(*z["road_min"]), int(rng.integers(z["patients"][0], z["patients"][1] + 1))) for _ in range(k)],
                 gap=rng.uniform(*z["gap_min"]), D=rng.uniform(lo, hi))
        a, b = pair(q)
        n += 1
        win += a < b
    return win / n


# ------------------------------------------------------------------ the rules turned round, one or two at a time
PLAN = [[d.DOOR + t for t in v] for v in d.offsets(BASE)]                        # planned injections, minutes after the planned end of bombardment
LAST = max(v[-1] for v in PLAN)
K0 = int(DL["injected_before"])


def run(place, D=None, policy="slide", k=1.0, early=0.0, close=None, full_beam=False):
    """Appointments lost, worked out on the clock of the hospital (another route than ds10_day.day, which counts from the door).

    policy "slide": all later appointments wait as long as the medicine is late; "fixed": who finds no vial at the planned hour goes
    without; "first": the first patient waits, the others keep their hour.  k: factor on every vial.  early: the campus starts so many
    minutes earlier.  close: no injection after this minute.  full_beam: the beam makes up what the stop has cost."""
    D = BASE["D"] if D is None else D
    late, k0 = {"road": (1,), "ward": (1,)}.get(place, (0, 1, 2)), K0 if place == "ward" else 0
    made_late = D if place in ("before", "beam") else 0.0
    have = k * 2 ** ((made_late - early) / T) * (d.beam_factor(D, d.BEAM) if place == "beam" and not full_beam else 1.0)
    need, supply, lost = [], [], 0
    for h, plan in enumerate(PLAN):
        if h not in late:
            continue
        s, rest = D - early, plan[k0:]
        used = sum(2 ** (t / T) for t in plan[:k0])
        supply.append(have * sum(2 ** (t / T) for t in plan) - used)
        if policy == "slide":
            at = [t + max(s, 0.0) for t in rest]
        elif policy == "first":
            at = [max(t, rest[0] + s) for t in rest]
        else:
            at = [t for t in rest if t >= rest[0] + s - 1e-9]
        if close is not None:
            at = [t for t in at if t <= close + 1e-9]
        lost += len(rest) - len(at)
        need.append([2 ** (t / T) for t in at])
    if place in ("before", "beam", "cell"):                                      # not divided yet
        need, supply = [[x for v in need for x in v]], [sum(supply)]
    return lost + sum(len(v) - d.served(v, a) for v, a in zip(need, supply))


def row(**kw):
    return {p: run(p, **kw) for p in d.PLACES}


@functools.lru_cache(None)
def rules():
    b, m = row(), 2 ** (DL["margin_min"] / T)
    out = {"base": b, "fixed": row(policy="fixed"), "first": row(policy="first"), "close": row(close=LAST), "more_beam": row(full_beam=True)}
    out["same_split"] = dict(b, beam=sum(d.lost_by_vial(BASE, d.beam_factor(BASE["D"], d.BEAM))), cell=b["tests"])
    out["fill_last"] = dict(b, tests=b["cell"])
    out["one_vial"] = {p: x[1] for p, x in d.day(dict(BASE, hosp=[BASE["hosp"][1]]), d.beam_min(d.VIALS[1] / d.KEEP), which=0).items()}
    out.update(margin=row(k=m), margin_fixed=row(k=m, policy="fixed"), margin_close=row(k=m, close=LAST),
               early_fixed=row(k=m, early=DL["margin_min"], policy="fixed"))
    return out


def shorter_gap(h, D=None):
    """Spacing (min) of the injections of hospital h with which its planned vial serves everybody after a delay D."""
    D = BASE["D"] if D is None else D
    road, n = BASE["hosp"][h]
    want, lo, hi = sum(d.shares(BASE)[h]), 0.0, BASE["gap"]
    for _ in range(60):
        g = (lo + hi) / 2
        s = sum(2 ** ((road + BASE["prep"] + D + g * j) / T) for j in range(n))
        lo, hi = (g, hi) if s < want else (lo, g)
    return g


def own_days():
    """The two days the reader builds: a fourth hospital (20 min, 6 patients); one van for all three (arrivals of Chapter 61's route table)."""
    four = dict(BASE, hosp=[*BASE["hosp"], (20.0, 6)])
    one = dict(BASE, hosp=[(r, n) for r, (_, n) in zip((40.0, 100.0, 180.0), BASE["hosp"])])
    f = d.factor(BASE["D"])
    return {"four": [d.lost_anew(four, f), sum(d.lost_by_vial(four, f))], "one": [d.lost_anew(one, f), sum(d.lost_by_vial(one, f))],
            "one_road": [sum(d.lost_by_vial(one, f)[i:]) for i in range(3)]}


# ------------------------------------------------------------------ the price of a margin
def price(m=None):
    m = DL["margin_min"] if m is None else m
    k = 2 ** (m / T)
    hvl = 10 * math.log(2) / c.MU_PB                                              # mm of lead, photons without a collision only
    b0, b1 = d.BEAM, d.beam_min(d.EOB * k)
    decade = -c.hv(59, "wall.zone_a.change_from_half_the_beam_hours_cm") / math.log10(2)
    return dict(k=k, eob=d.EOB * k, beam0=b0, beam1=b1, per_min=2 ** (b0 / T) - 1, wall_cm=decade * math.log10(b1 / b0),
                lead_mm=hvl * math.log2(k), hvl=hvl, cell_ratio=1000 * d.EOB / c.BATCH57_MBQ, cell_mm=hvl * math.log2(1000 * d.EOB / c.BATCH57_MBQ),
                at_half_life=d.beam_min(d.SAT / 2 * k) - T)


def per_minute(b):
    """Beam minutes that pay for one minute of decay, when the beam already runs b minutes: d/dm of beam_min(A 2^(m/T))."""
    return 2 ** (b / T) - 1


def topup():
    """Extra beam x at the end so that the interrupted batch ends with the planned activity; the first part decays on during x."""
    A = d.EOB * d.beam_factor(BASE["D"], d.BEAM)
    return T / math.log(2) * math.log((d.SAT - A) / (d.SAT - d.EOB))


def keys():
    """expected/ds10_keys.json: handover.py takes these keys over as they stand."""
    x, p = d.day(BASE, d.BEAM), price()
    day = f"hospital batch filled to exactly the need of 18 patients with 15 % residue, no margin; delay {BASE['D']:.0f} min; appointments slide; new division possible until the vials are filled (A-1216, c)"
    one = lambda v, u, n: dict(value=float(v), unit=u, note=n, tag="m", source="companion/ch61/ds10_day.py, ds10_turn.py", retrieved="2026-12-24")   # noqa: E731
    where = dict(before="before the beam is switched on", beam="middle of the bombardment, beam minutes not made up", cell="synthesis, before the vials are filled",
                 tests="quality tests, after the vials are filled", road="on the road, van of hospital B only", ward="hospital B after three injections")
    out = {f"ds10.lost_{k}": one(x[k][1], "count", f"appointments lost, delay {where[k]}; {day}") for k in d.PLACES}
    out["ds10.exact_batch_GBq"] = one(d.EOB, "GBq", "activity at end of bombardment that serves 18 patients with 15 % residue and NO margin (Chapters 58, 60, 61)")
    out["ds10.margin_beam_min"] = one(p["beam1"] - p["beam0"], "min", f"more beam time for a margin of {DL['margin_min']:.0f} min in every vial; one target, {d.CURRENT:.0f} uA, beam {d.BEAM:.1f} min; covers one delay, and only if appointments slide")
    out["ds10.margin_activity"] = one(p["k"] - 1, "fraction", f"more activity for a margin of {DL['margin_min']:.0f} min; base: the batch without margin")
    with open(os.path.join(c.HERE, "expected", "ds10_keys.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)


def main():
    r = c.Report()
    r.line("Task 3: the length of the delay (new division before filling, filled vials)")
    for t, a, b in steps():
        r.kv(f"from {t:.1f} min", f"{a}   {b}")
    r.kv("first tie", first_tie(BASE, step=STEP), ".1f", "min")
    r.line("First tie with one input changed (min)")
    for k in INPUTS:
        r.kv(f"  {k}", "  ".join(f"{x:.2f}: {ties()[k, x]:.1f}" for x in sorted(1 + s * f for f in CH["fractions"] for s in (-1, 1))))
    for f, v in together().items():
        r.kv(f"all inputs, {f:.0%}: smallest, 5th percentile, median, share above 25 min", f"{v[0]:.1f}  {v[1]:.1f}  {v[2]:.1f}  {v[3]:.3f}")
    for lo, hi in ((1, 15), (15, 30), (30, 60), (60, 120)):
        r.kv(f"invented days, delay {lo} to {hi} min: fewer lost before filling", 100 * invented_days(lo, hi), ".1f", "%")
    r.line("The rules changed one at a time: " + ", ".join(d.PLACES))
    for k, v in rules().items():
        r.kv(f"  {k}", "  ".join(str(v[p]) for p in d.PLACES))
    r.kv("shorter spacing that saves all, hospitals A, B, C", ", ".join(f"{shorter_gap(h):.1f}" for h in range(3)), "", "min")
    r.kv("days of the reader: [synthesis, tests] and one van late before A, B, C", str(own_days()))
    r.line()
    p = price()
    r.line("Task 4: ten minutes in advance")
    for k, v in p.items():
        r.kv(f"  {k}", v, ".4f")
    r.kv("beam minutes per minute, beam 10, 20, 60, 110 min", ", ".join(f"{per_minute(b):.2f}" for b in (10, 20, 60, 110)))
    r.kv("more beam after the stop in the middle", topup(), ".2f", "min")
    q = dict(puzzle.BASE, road=d.HOSP[1][0])
    A = puzzle.need(q)
    r.line("Second code (puzzle.py, syringe after syringe): van B late by 0, 10, 30, 60: " + ", ".join(str(6 - puzzle.served_one(A, 0.0, x, q)[0]) for x in (0, 10, 30, 60)))
    r.save(c.out("ds10_turn"))
    keys()


if __name__ == "__main__":
    main()
