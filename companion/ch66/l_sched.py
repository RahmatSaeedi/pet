r"""Lesson k-sched: packing preventive jobs into the shared outage and what the outages do to weekly supply
continuity (A-1314).  Cycle basis read from Chapter 14, partner outage from Chapter 27, weekly reactor
availability from Chapter 5's printed output.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
SC = c.SC
G14 = "companion/ch14/expected/l_hrr_cycle.txt"
cyc = c.read_kv(G14, "cycles per year")
fpd = c.read_kv(G14, "full-power days per cycle")
out_d = c.read_kv(G14, "teaching outage between cycles")
frac = c.read_kv(G14, "time fraction at power")
q_partner = float(data.reg("ch27.unit_out_probability"))
a_week = c.read_row("companion/ch05/expected/we8_lu177.txt", "reactor")
a_week = float(a_week[2])
weeks = int(SC["weeks"])
r = Report()
r.line("Annual calendar from the Chapter 14 cycle basis (read, not restated)")
r.kv("full-power days per cycle", fpd, ".2f", "d")
r.kv("outage between cycles", out_d, ".1f", "d")
r.kv("cycles per year", cyc, ".3f")
r.kv("planned outage days per year", cyc * out_d, ".2f", "d")
r.kv("same in weeks", cyc * out_d / 7, ".2f", "wk")
r.kv("time fraction at power (Chapter 14)", frac, ".4f")
r.line()
jobs = sorted(SC["pm_jobs_d"], reverse=True)
cap = SC["shared_outage_d"]
r.line("Preventive jobs (crew-days), shared outage of %.0f d" % cap)
r.kv("jobs", len(jobs))
r.kv("total work", sum(jobs), ".1f", "crew-d")
fits = [j for j in jobs if j <= cap]
long_ = [j for j in jobs if j > cap]
r.kv("jobs that fit inside one outage", len(fits))
r.kv("jobs longer than the outage", len(long_))
r.kv("work in the jobs that fit", sum(fits), ".1f", "crew-d")
# [start: pack]
def first_fit_decreasing(items, capacity):
    """each bin is one crew's work in the outage; returns the bins."""
    bins = []
    for x in sorted(items, reverse=True):
        for b in bins:
            if sum(b) + x <= capacity + 1e-9:
                b.append(x)
                break
        else:
            bins.append([x])
    return bins
# [end: pack]
bins = first_fit_decreasing(fits, cap)
r.kv("crews needed (first-fit decreasing)", len(bins))
r.kv("lower bound  ceil(work / capacity)", math.ceil(sum(fits) / cap))
for i, b in enumerate(bins):
    r.line("  crew %d: %s  = %.1f d" % (i + 1, " + ".join("%g" % x for x in b), sum(b)))
r.kv("idle crew-days at %d crews" % len(bins), len(bins) * cap - sum(fits), ".1f")
r.line()
r.line("Jobs that do not fit: run in an extended outage every n-th cycle")
rows = []
for j in long_:
    for k in (1, 2, 4):
        extra = max(0.0, j - cap)
        rows.append([j, k, extra, extra * cyc / k])
r.table(["job d", "every n cycles", "extra d each time", "extra d per year"], rows, [".0f", ".0f", ".1f", ".2f"])
r.kv("sum of extra days per year, all long jobs every 2nd cycle", sum(max(0.0, j - cap) * cyc / 2 for j in long_), ".2f", "d")
r.line()
r.line("Weekly supply continuity: reactor and one partner")
r.kv("reactor weekly availability (Chapter 5)", a_week, ".2f")
r.kv("partner outage probability per week (Chapter 27)", q_partner, ".2f")
plan_w = cyc * out_d / 7.0
q_u = 1.0 - a_week / (1.0 - plan_w / weeks)   # (1 - planned)(1 - unplanned) = a_week
r.kv("planned weeks per year", plan_w, ".3f", "wk")
r.kv("planned share of the year", plan_w / weeks, ".4f")
r.kv("implied unplanned weekly unavailability", q_u, ".4f")
both_ind = (1 - a_week) * q_partner
r.kv("P(both down), independent weeks", both_ind, ".4f")
r.kv("weeks without supply per year, independent", both_ind * weeks, ".3f", "wk")
r.kv("planned weeks avoid the partner's", q_u * q_partner * weeks, ".3f", "wk")
r.line()
# [start: year]
def simulate_year(rnd, aligned):
    partner = [rnd.random() < q_partner for _ in range(weeks)]
    np_ = int(plan_w) + (1 if rnd.random() < plan_w - int(plan_w) else 0)
    if aligned:
        free = [w for w in range(weeks) if not partner[w]]
        planned = set(rnd.sample(free, np_))
    else:
        planned = set(rnd.sample(range(weeks), np_))
    dead = 0
    for w in range(weeks):
        reactor_down = (w in planned) or (rnd.random() < q_u)
        dead += reactor_down and partner[w]
    return dead
# [end: year]
N = 40000
rnd = random.Random(int(data.reg("ops66.records")["seed"]) + 100)
rows, res = [], {}
for lab, al in (("planned weeks anywhere", False), ("planned weeks avoid partner", True)):
    xs = [simulate_year(rnd, al) for _ in range(N)]
    mean = sum(xs) / N
    se = math.sqrt(sum((x - mean) ** 2 for x in xs) / (N - 1) / N)
    res[al] = (mean, se)
    rows.append([lab, mean, se, N])
r.table(["policy", "weeks lost / a", "se", "years"], rows, ["", ".4f", ".4f", ".0f"])
ex_ind = both_ind * weeks
r.kv("analytic, anywhere (independent weeks)", ex_ind, ".4f", "wk")
r.kv("(simulated - analytic) / se", (res[False][0] - ex_ind) / res[False][1], ".2f")
r.kv("analytic, avoid  q_u q_partner W", q_u * q_partner * weeks, ".4f", "wk")
r.kv("(simulated - analytic) / se", (res[True][0] - q_u * q_partner * weeks) / res[True][1], ".2f")
r.kv("weeks saved by aligning", res[False][0] - res[True][0], ".3f", "wk")
r.line()
r.line("Weekly Mo-99 batches: one batch needs %.0f d of irradiation" % SC["irradiation_d"])
r.kv("share of a 7-day week used", SC["irradiation_d"] / 7, ".3f")
r.kv("batches lost per year, reactor outage weeks", plan_w * SC["mo_batches_per_week"], ".2f")
r.kv("cyclotron service windows", int(SC["cyclotron_windows"]))
r.kv("days per window", SC["cyclotron_window_d"], ".0f", "d")
sep = 1 - (1 - plan_w / weeks) * (1 - SC["cyclotron_windows"] * SC["cyclotron_window_d"] / SC["year_d"])
r.kv("share of weeks with a planned stop, windows apart", sep, ".4f")
r.kv("share if all windows sit inside the outage weeks", plan_w / weeks, ".4f")
if MAIN:
    r.save(c.out("l_sched"))
c.publish(sched_planned_d=cyc * out_d, sched_plan_w=plan_w, sched_q_u=q_u, sched_crews=len(bins),
          sched_weeks_ind=ex_ind, sched_weeks_any=res[False][0], sched_weeks_any_se=res[False][1],
          sched_weeks_avoid=res[True][0], sched_weeks_avoid_se=res[True][1], sched_years=N,
          sched_weeks_avoid_ex=q_u * q_partner * weeks)
