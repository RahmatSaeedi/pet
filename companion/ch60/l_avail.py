r"""Lessons g-avail and g-maint: scanner availability from failures, repairs and planned windows,
two scanners together, three maintenance strategies, staggering the windows and the backlog a
window leaves.  The Monte Carlo prints the standard error of its own estimator and its year count."""
import math

import numpy as np

import common as c
import model as m

REL = c.REL
NPD = c.base_params()["n_per_scanner"]
NS = c.PET_SCANNERS
YRS = c.C34["days_per_year"]
SLOT = c.ACQ + c.OVERHEAD
ABSORB = REL["overtime_h"] * 60.0 / SLOT          # patients the other scanner can add in overtime


def strategy(name):
    f, mt, pm_n = REL["failures_per_year"], REL["mttr_days"], REL["pm_per_year"]
    if name == "run to failure":
        return f * REL["rtf_failure_factor"], mt, 0.0
    if name == "contract":
        return f, mt * REL["contract_mttr_factor"], pm_n
    return f, mt, pm_n


# ---------------------------------------------------------------- one scanner, three strategies
r = c.Report()
# [start: avail]
def availability(f, mttr, pm_n, pm_d):
    return (m.avail_simple(f, mttr, pm_n, pm_d),
            m.avail_renewal(f, mttr, pm_n, pm_d))
# [end: avail]
rows = []
for nm in ("run to failure", "time-based PM", "contract"):
    f, mt, pn = strategy(nm)
    a_s, a_r = availability(f, mt, pn, REL["pm_days"])
    down_d = 365.0 * (1 - a_r)
    rows.append((nm, f, mt, pn, a_s, a_r, down_d))
r.table(["strategy", "fail/a", "MTTR d", "PM/a", "A simple", "A renewal", "down d/a"],
        [list(x) for x in rows], ["s", ".1f", ".2f", ".0f", ".5f", ".5f", ".2f"],
        widths=[15, 6, 6, 4, 8, 9, 8])
r.line()
f, mt, pn = strategy("time-based PM")
r.kv("MTBF between failures (up days / f)", (365 - pn * REL["pm_days"]) / f, ".2f", "d")
r.kv("planned days per year", pn * REL["pm_days"], ".1f", "d")
r.kv("pet.availability (register A-007)", c.AVAIL, ".2f")
r.kv("this suite's scanner availability", m.avail_renewal(f, mt, pn, REL["pm_days"]), ".5f")
r.kv("Chapter 57 cell availability (read)", c.ho(57, "reliability.cell_availability"), ".5f")
c.save(r, "l_avail")

# ---------------------------------------------------------------- two scanners, expected loss
r = c.Report()
rows = []
for nm in ("run to failure", "time-based PM", "contract"):
    f, mt, pn = strategy(nm)
    a = m.avail_renewal(f, mt, pn, REL["pm_days"])
    p = m.k_of_n(a, NS)
    lost_day = p[1] * max(0.0, NPD - ABSORB) + p[0] * NS * NPD
    rows.append((nm, a, p[2], p[1], p[0], lost_day, lost_day * YRS))
# [start: kofn]
f, mt, pn = strategy("time-based PM")
a = m.avail_renewal(f, mt, pn, REL["pm_days"])
p = m.k_of_n(a, NS)
lost_per_day = p[1] * max(0.0, NPD - ABSORB) + p[0] * NS * NPD
# [end: kofn]
r.table(["strategy", "A", "both up", "one up", "none up", "lost/day", "lost/a"],
        [list(x) for x in rows], ["s", ".5f", ".5f", ".5f", ".6f", ".4f", ".1f"],
        widths=[15, 8, 8, 8, 8, 8, 7])
r.line()
r.kv("overtime absorbs (patients/day)", ABSORB, ".3f")
r.kv("slots per scanner-day", NPD, "d")
r.kv("expected scanner-days down per year (PM)", 2 * 365 * (1 - a), ".2f")
r.kv("single-scanner clinic, lost per year", NPD * (1 - a) * YRS, ".1f", "patients")
r.kv("two scanners, lost per year", lost_per_day * YRS, ".1f", "patients")
r.kv("expected both down, days per year", 365 * p[0], ".3f")
c.save(r, "l_kofn")

# ---------------------------------------------------------------- Monte Carlo of the year
r = c.Report()
N = int(REL["n_sim_years"])
rng = np.random.default_rng(int(REL["seed"]))
f, mt, pn = strategy("time-based PM")
pm0, pm1 = REL["pm_start_day"]
res = {"stag": [], "sync": []}
for y in range(N):
    u0 = m.sim_year(f, mt, pm0, REL["pm_days"], rng, REL["grid_dt_d"])
    u1 = m.sim_year(f, mt, pm1, REL["pm_days"], rng, REL["grid_dt_d"])
    u1s = m.sim_year(f, mt, pm0, REL["pm_days"], rng, REL["grid_dt_d"])
    for key, b in (("stag", u1), ("sync", u1s)):
        both = np.mean(u0 & b)
        none = np.mean(~u0 & ~b)
        one = 1.0 - both - none
        res[key].append((both, one, none, np.mean(u0), np.mean(b)))
arr = {k: np.array(v) for k, v in res.items()}
r.line(f"{N} simulated years per row, grid {REL['grid_dt_d']} d, seed {int(REL['seed'])}")
rows = []
for key, nm in (("stag", "windows staggered"), ("sync", "windows together")):
    a_ = arr[key]
    mu = a_.mean(axis=0)
    se = a_.std(axis=0, ddof=1) / math.sqrt(N)
    lost = a_[:, 1] * max(0.0, NPD - ABSORB) + a_[:, 2] * NS * NPD
    rows.append((nm, mu[0], mu[1], mu[2] * 100, se[2] * 100, lost.mean() * YRS, lost.std(ddof=1) / math.sqrt(N) * YRS))
r.table(["case", "both up", "one up", "none %", "se %", "lost/a", "se"],
        [list(x) for x in rows], ["s", ".5f", ".5f", ".4f", ".6f", ".2f", ".2f"],
        widths=[18, 8, 8, 8, 7, 7, 6])
r.line()
a_mc = float(arr["stag"][:, 3].mean())
r.kv("scanner availability, simulation", a_mc, ".5f")
r.kv("  se", float(arr["stag"][:, 3].std(ddof=1) / math.sqrt(N)), ".5f")
r.kv("scanner availability, renewal formula", m.avail_renewal(f, mt, pn, REL["pm_days"]), ".5f")
r.kv("scanner availability, simple formula", m.avail_simple(f, mt, pn, REL["pm_days"]), ".5f")
r.kv("both down, independent formula", (1 - m.avail_renewal(f, mt, pn, REL["pm_days"])) ** 2 * 100, ".4f", "%")
c.save(r, "l_mc")

# ---------------------------------------------------------------- the backlog a window leaves
r = c.Report()
rows = []
# [start: backlog]
for d in (1.0, 1.5, 3.0, 5.0):
    displaced = d * NPD
    net = d * max(0.0, NPD - ABSORB)
    both_ot = NS * ABSORB
    clear = net / both_ot
    rows.append((d, displaced, net, clear))
# [end: backlog]
r.table(["window d", "displaced", "left after OT", "days to clear"],
        [list(x) for x in rows], [".1f", ".1f", ".2f", ".2f"])
r.line()
r.kv("overtime per scanner", REL["overtime_h"], ".1f", "h")
r.kv("patients per overtime hour", 60.0 / SLOT, ".3f")
r.kv("clearing rate, both scanners", NS * ABSORB, ".3f", "patients/day")
r.kv("one 1-day PM window, patients displaced", NPD, "d")
r.kv("two PM windows a year, per scanner", REL["pm_per_year"] * REL["pm_days"] * NPD, ".1f", "patients")
c.save(r, "l_maint")
