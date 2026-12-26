"""WE 4-4 (E): patient doses over the life of a Ge-68/Ga-68 generator, and
the cost per dose.

The Ga-68 need of the catchment (Chapter 1: NET and prostate indications)
is grouped on Ga-68 days. Every Ga-68 day is planned with the best elution
schedule of WE 4-2 (at most three elutions). The Ge-68 activity of a week is
taken at the week's last Ga-68 day (conservative); the column is in
equilibrium at the start of each Ga-68 day. The decay runs over calendar
weeks and the need over working weeks: 18 months hold 78 calendar weeks but
only 75 working weeks (50 a year). Prices are illustrative teaching values
(A-064), not market prices.
"""
from __future__ import annotations

import functools
import math

import inputs
from inputs import data, model, hhmm
from homayoun.report import Report, write_csv

L1 = inputs.lam_of("Ge-68", "min")
L2 = inputs.lam_of("Ga-68", "min")
DAY = 1440.0
WEEKDAYS = {2: [1, 3], 3: [0, 2, 4], 5: [0, 1, 2, 3, 4]}


def shelf_weeks() -> int:
    return math.floor(data.reg("gen_ge68.shelf_life_months") * 365.25 / 12 / 7)


def day_types(dpw: int):
    """The real annual need spread over the Ga-68 days: (n0, p) with n0
    patients on a fraction 1 - p of the days and n0 + 1 on a fraction p,
    so that the mean per Ga-day is exactly need / (dpw * weeks)."""
    net, pro = inputs.ga_patients_per_year()
    per_day = (net + pro) / (dpw * data.reg("ga68.weeks_per_year"))
    n0 = math.floor(per_day)
    return n0, per_day - n0


@functools.lru_cache(maxsize=None)
def _best(a1: float, n: int):
    """Best schedule for a day with n patients and Ge-68 activity a1."""
    inj = inputs.ga_injection_times(n)
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    eta = data.reg("gen_ge68.eta_el")
    t0 = hhmm(data.reg("ga68.earliest_elution"))
    last = inj[-1] - sum(dur)
    grid = [t0 + 15.0 * k for k in range(int((last - t0) // 15) + 1)]
    served, el, _ = model.best_schedule(a1, L1, L2, eta, dur, y_dc,
                                        eta_post, a_inj, inj, grid, 3)
    return len(served), (len(el) if served else 0)   # no batch for nobody


@functools.lru_cache(maxsize=None)
def weekly(a_cal_mbq: float, dpw: int, weeks: int):
    """[(week, a1, patients per day, served per day, elutions per day)],
    as averages over the two day types (n0 and n0 + 1 patients) so that
    the need is the real annual need (no rounding up)."""
    n0, p = day_types(dpw)
    out = []
    for w in range(weeks):
        day = 7 * w + WEEKDAYS[dpw][-1]
        a1 = model.column_at_day_start(a_cal_mbq, L1, day * DAY)
        s0, k0 = _best(a1, n0)
        s1, k1 = _best(a1, n0 + 1)
        out.append((w, a1, n0 + p, (1 - p) * s0 + p * s1,
                    (1 - p) * k0 + p * k1, s0 == n0 and s1 == n0 + 1))
    return out


def working_weeks() -> float:
    """Working weeks within the shelf life."""
    return (data.reg("gen_ge68.shelf_life_months") / 12.0
            * data.reg("ga68.weeks_per_year"))


# [start: solve]
def scenario(a_cal_gbq: float, price: float, dpw: int):
    weeks = shelf_weeks()
    rows = weekly(a_cal_gbq * 1000, dpw, weeks)
    share = working_weeks() / weeks          # weeks without work are lost
    need = share * sum(x[2] * dpw for x in rows)
    served = share * sum(x[3] * dpw for x in rows)
    batches = share * sum(x[4] * dpw for x in rows)
    # weeks in which every patient was served
    full = next((x[0] for x in rows if not x[5]), weeks)
    cost = data.reg("econ04.cost_per_batch_EUR")
    ext = data.reg("econ04.price_external_dose_EUR")
    per_served = model.cost_per_dose(price, batches, cost, served)
    per_patient = (price + batches * cost + (need - served) * ext) / need
    return dict(need=need, served=served, batches=batches, full=full,
                per_served=per_served, per_patient=per_patient)


def solve():
    gens = [(data.reg("gen_ge68.a_cal_GBq"),
             data.reg("econ04.price_generator_EUR")),
            (data.reg("gen_ge68.a_cal_large_GBq"),
             data.reg("econ04.price_generator_large_EUR"))]
    return {(a, dpw): scenario(a, p, dpw)
            for a, p in gens for dpw in (2, 3, 5)}
# [end: solve]


def label_check():
    """Model vs the SmPC table: eluted Ga-68 at start and end of shelf life."""
    a = data.reg("gen_ge68.a_cal_GBq")
    eta = data.reg("gen_ge68.eta_el")
    t = data.reg("gen_ge68.shelf_life_months") * 365.25 / 12 * DAY
    k = model.equilibrium_ratio(L1, L2)
    return eta * a * k, eta * a * k * math.exp(-L1 * t), math.exp(-L1 * t)


def main():
    net, pro = inputs.ga_patients_per_year()
    res = solve()
    r = Report()
    r.kv("Ga-68 need (NET + prostate)", net + pro, ".0f", "patients/a")
    r.kv("shelf life: calendar weeks", shelf_weeks(), "d")
    r.kv("shelf life: working weeks", working_weeks(), ".0f")
    for dpw in (2, 3, 5):
        n0, p = day_types(dpw)
        r.kv(f"{dpw} d/wk: patients per Ga-day", f"{n0} on {1 - p:.2f}, "
             f"{n0 + 1} on {p:.2f} of days")
    s0, s1, left = label_check()
    r.kv("model: eluted at calibration", s0, ".3f", "GBq")
    r.kv("model: eluted at end of shelf life", s1, ".3f", "GBq")
    r.kv("Ge-68 left at end of shelf life", left, ".3f")
    lab0, lab1 = data.reg("gen_ge68.smpc_eluted_start_end_GBq")
    r.kv("label minimum eluted, start / end", f"{lab0:.2f} / {lab1:.2f}", unit="GBq")
    r.kv("label ratio end / start", lab1 / lab0, ".3f")
    r.line()
    rows = []
    for (a, dpw), v in res.items():
        rows.append([f"{a:.2f}", dpw, v["need"], v["served"],
                     100 * v["served"] / v["need"], v["full"], v["batches"],
                     v["per_served"], v["per_patient"]])
    r.table(["GBq", "d/wk", "need", "served", "%", "full wk", "batches",
             "EUR/dose", "EUR/pt"], rows,
            ["s", "d", ".0f", ".0f", ".1f", "d", ".0f", ".0f", ".0f"])
    r.line()
    r.line("need, served: patient doses over the shelf life; full wk: weeks")
    r.line("in which every Ga-68 patient was served; EUR/dose: (generator +")
    r.line("batches) / doses served; EUR/pt: the same plus an external dose")
    r.line("for every patient not served, divided by all patients.")
    r.save("companion/ch04/expected/we4_life.txt")

    eta = data.reg("gen_ge68.eta_el")
    pts = []
    small = weekly(data.reg("gen_ge68.a_cal_GBq") * 1000, 2, shelf_weeks())
    large = weekly(data.reg("gen_ge68.a_cal_large_GBq") * 1000, 2, shelf_weeks())
    for (w, a1, n, s, *_), (_, a1l, _, sl, *_) in zip(small, large):
        pts.append([w, s, sl, eta * a1 / 1000, eta * a1l / 1000])
    write_csv("diagrams/data/ch04-life.csv", ["w", "s", "sl", "e", "el"], pts)


if __name__ == "__main__":
    main()
