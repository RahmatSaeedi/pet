"""Chapter 1 lesson (sec-ch01-i-queue): the queue formula describes a day that
never ends; a scanner opens empty every morning. How long does a patient wait
on a real day, and what grows instead?

Three computations, all for one scanner with 9 places of 45 min (405 min):
  day      n = 7, 8, 9 booked patients spread over the day, first patient at
           opening, empty waiting room; Lindley's recursion
           W_(j+1) = max(W_j + S_j - T_(j+1), 0); gamma-distributed service
           times S (c_s^2 = 0.1) and gaps T (c_a^2 = 0.25 booked, 1 walk-in)
  endless  the same recursion run on for thousands of patients: the situation
           Kingman's formula (eq-ch01-kingman) is written for
  list     patients without a place are carried to tomorrow; referrals of a
           day are Poisson, 18 places; exact distribution, no sampling
Checks against results known without simulation: exponential S and T (M/M/1)
give E[W] = rho/(1-rho) s in the endless day and E[W_2] = rho/(1+rho) s for
the second patient of the day.

Outputs: companion/ch01/expected/queue_day.txt
         diagrams/data/ch01-queue-day.csv, ch01-queue-list.csv
"""
from __future__ import annotations

import math

import numpy as np

from inputs import data, model
from homayoun.report import Report, write_csv

SEED = 1308
DAYS = 1_000_000                    # simulated days per case
RUNS, BURN, KEEP = 4000, 4000, 8000     # endless day: runs x patients
SLOT = data.reg("pet.slot_min")
PLACES = model.capacity_per_day(1, data.reg("pet.day_hours"),
                                data.reg("pet.availability"), SLOT)
CA_WALK, CA_BOOK, CS = data.reg("ch01_teaching.queue_cv2")        # A-019


def gamma(rng, mean: float, cv2: float, size):
    """Gamma-distributed times with the given mean and squared coefficient of
    variation (cv2 = 1 is the exponential distribution)."""
    return rng.gamma(1.0 / cv2, mean * cv2, size)


# [start: day]
def day(rng, n: int, ca2: float, cs2: float, gap: float, days: int = DAYS):
    """Wait of each of the n patients of a day that starts empty."""
    w = np.zeros((n, days))
    for j in range(1, n):
        s = gamma(rng, SLOT, cs2, days)
        t = gamma(rng, gap, ca2, days)
        w[j] = np.maximum(w[j - 1] + s - t, 0.0)
    return w
# [end: day]


def mean_se(x):
    """Mean of independent values and the standard error of that mean."""
    return float(np.mean(x)), float(np.std(x, ddof=1) / math.sqrt(len(x)))


def endless(rng, rho: float, ca2: float, cs2: float):
    """Mean wait of a day that never ends, with the standard error over
    independent runs."""
    gap = SLOT / rho
    w = np.zeros(RUNS)
    total = np.zeros(RUNS)
    for j in range(BURN + KEEP):
        w = np.maximum(w + gamma(rng, SLOT, cs2, RUNS) - gamma(rng, gap, ca2, RUNS), 0.0)
        if j >= BURN:
            total += w
    return mean_se(total / KEEP)


def shared(rng, n: int, ca2: float, cs2: float, gap: float, days: int = DAYS):
    """Two scanners, one list of n patients: day mean of each simulated day."""
    free = np.zeros((2, days))
    t = np.zeros(days)
    total = np.zeros(days)
    last = None
    for j in range(n):
        if j:
            t = t + gamma(rng, gap, ca2, days)
        k = np.argmin(free, axis=0)
        f = free[k, np.arange(days)]
        start = np.maximum(t, f)
        last = start - t
        total += last
        free[k, np.arange(days)] = start + gamma(rng, SLOT, cs2, days)
    return total / n, last


def poisson_pmf(mu: float, kmax: int):
    p = np.empty(kmax + 1)
    p[0] = math.exp(-mu)
    for k in range(1, kmax + 1):
        p[k] = p[k - 1] * mu / k
    return p


# [start: waiting_list]
def waiting_list(mus, places: int, size: int = 4000):
    """Mean number of patients on the list at the end of each day, when day d
    has Poisson(mus[d]) referrals; exact, starting from an empty list."""
    p = np.zeros(size)
    p[0] = 1.0
    out = []
    for mu in mus:
        q = np.convolve(p, poisson_pmf(mu, int(mu + 12 * math.sqrt(mu) + 10)))
        p = np.zeros(size)
        p[0] = q[:places + 1].sum()
        rest = q[places + 1:places + size]
        p[1:1 + len(rest)] = rest
        out.append(float(np.dot(np.arange(size), p)))
    return out
# [end: waiting_list]


def main():
    r = Report()
    r.line(f"One scanner, {PLACES} places of {SLOT:.0f} min, gamma-distributed times")
    r.line(f"c_s^2 = {CS}; booked c_a^2 = {CA_BOOK}; walk-in c_a^2 = {CA_WALK}")
    r.line(f"{DAYS} simulated days, seed {SEED}; +- is the standard error of the mean")
    r.line()
    window = PLACES * SLOT
    for name, ca2 in (("booked", CA_BOOK), ("walk-in", CA_WALK)):
        tab = []
        for n in (PLACES - 2, PLACES - 1, PLACES):
            rho = n / PLACES
            rng = np.random.default_rng([SEED, n, int(100 * ca2)])
            w = day(rng, n, ca2, CS, window / n)
            m, se = mean_se(w.mean(axis=0))
            ml, sel = mean_se(w[-1])
            if n < PLACES:
                e, see = endless(rng, rho, ca2, CS)
                k = model.kingman_wait(rho, ca2, CS, SLOT)
                tail = [f"{k:.1f}", f"{e:.1f} +- {see:.2f}"]
            else:
                tail = ["no limit", "no limit"]
            over30 = 100 * float(np.mean(w[-1] > 30.0))
            tab.append([n, rho, f"{m:.2f} +- {se:.2f}", f"{ml:.2f} +- {sel:.2f}",
                        over30, *tail])
        r.line(f"{name} patients: wait in min")
        r.table(["n", "rho", "day mean", "last patient", "last>30 %",
                 "formula", "endless day"], tab,
                ["d", ".3f", "s", "s", ".1f", "s", "s"])
        r.line()

    r.line("Two scanners sharing one list (18 places), booked patients")
    tab = []
    for n in range(2 * PLACES - 4, 2 * PLACES + 1):
        rng = np.random.default_rng([SEED, 2, n])
        m, last = shared(rng, n, CA_BOOK, CS, window / n)
        tab.append([n, n / (2 * PLACES), "{:.2f} +- {:.2f}".format(*mean_se(m)),
                    "{:.2f} +- {:.2f}".format(*mean_se(last))])
    r.table(["patients", "rho", "day mean", "last patient"], tab, ["d", ".3f", "s", "s"])
    r.line()

    r.line("Check against exact results: exponential times, rho = 8/9")
    rho = (PLACES - 1) / PLACES
    rng = np.random.default_rng([SEED, 99])
    w = day(rng, 2, 1.0, 1.0, SLOT / rho)
    r.kv("second patient, simulated", "{:.3f} +- {:.3f}".format(*mean_se(w[1])), "s", "min")
    r.kv("second patient, exact rho/(1+rho) s", rho / (1 + rho) * SLOT, ".3f", "min")
    e, see = endless(rng, 0.8, 1.0, 1.0)
    r.kv("endless day at rho = 0.8, simulated", f"{e:.1f} +- {see:.1f}", "s", "min")
    r.kv("endless day at rho = 0.8, exact rho/(1-rho) s", 4 * SLOT, ".1f", "min")
    r.line()

    places2 = 2 * PLACES
    wd = data.reg("campus.work_days")
    r.line(f"Waiting list: {places2} places a day, Poisson referrals, empty on day 1")
    tab = []
    for mu in (14.0, 15.0, 16.0, 17.0, 18.0):
        path = waiting_list([mu] * wd, places2)
        tab.append([mu, mu / places2, path[wd // 2 - 1], path[-1], path[-1] / places2])
    r.table(["referrals/d", "rho", "list, half a year", "list, one year", "as days"], tab,
            [".0f", ".3f", ".1f", ".1f", ".1f"])
    r.line()

    import we5_mc
    _, n_mc = we5_mc.simulate(we5_mc.SEED1)
    p50 = [float(np.percentile(n_mc[y - 1], 50)) / wd for y in range(1, 11)]
    mus = [p50[y - 1] for y in range(1, 9) for _ in range(wd)]
    path = waiting_list(mus, places2)
    with3 = waiting_list(mus, 3 * PLACES)
    rho_p = data.reg("ch01_teaching.planned_utilization")       # A-000
    r.kv(f"days to clear one lost day at rho = {rho_p:g}", rho_p / (1 - rho_p), ".1f")
    r.line()
    r.line("The median decade of WE 1-5 with two scanners and no third one")
    tab = []
    for y in range(4, 9):
        tab.append([y, p50[y - 1], p50[y - 1] / places2, path[y * wd - 1],
                    path[y * wd - 1] / places2, with3[y * wd - 1]])
    r.table(["year", "referrals/d", "rho", "list, year end", "as days",
             "3 scanners"], tab, ["d", ".1f", ".2f", ".0f", ".0f", ".2f"])
    r.save("companion/ch01/expected/queue_day.txt")

    # plot data: wait by position in the day, for a day that would not close
    rows = []
    rng = np.random.default_rng([SEED, 7])
    long7 = day(rng, 40, CA_BOOK, CS, window / 7, 200_000).mean(axis=1)
    long8 = day(rng, 40, CA_BOOK, CS, window / 8, 200_000).mean(axis=1)
    for j in range(40):
        rows.append([j + 1, float(long7[j]), float(long8[j])])
    write_csv("diagrams/data/ch01-queue-day.csv", ["p", "seven", "eight"], rows)
    rows = [[0.0 + 1, 0.0]]
    for d in range(10, 8 * wd + 1, 10):
        rows.append([1 + d / wd, path[d - 1]])
    write_csv("diagrams/data/ch01-queue-list.csv", ["year", "list"], rows)


if __name__ == "__main__":
    main()
