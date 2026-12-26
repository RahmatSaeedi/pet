r"""DS-XI: one calendar and one budget for the plan of Part XI, by one simulation of the finished models.

Loaded, not rebuilt: Chapter 62's 18 tasks, Chapter 65's network of tests with its repeats, Chapter 69's cost
lines and list of risks. Values come by name from registers and hand-over files, never from a printed row.
Two studio inputs: ds11.plan (A-1377). No date, budget or test here is a design value or called adequate."""
import json
import math
import os

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.chapters import load
from homayoun.report import ROOT, Report

C65 = load(65, "common")
M65 = load(65, "model")
P = data.reg("ds11.plan")
RK = {n: (p, med, sd) for n, p, med, sd in c.RSK["register"]}
SLIP, REWORK, GROUND = "equipment_delivery_slip", "commissioning_rework", "site_ground"
IDLE = c.DLY["standby_Mcu_per_d"]
EMPTY = c.DLY["early_cost_Mcu_per_d"]          # finished building, empty until the announced day
BUY = ("manufacture", "ship", "b_make", "b_ship")
LOST = c.C43X["margin_per_exam"] * c.FDG_DOSES_PER_A / 365.0 / 1e6
MULT = (1.0 + c.CBS["epcm_fraction"]) * (1.0 + c.CBS["owner_fraction"])
CREW = {f"test_{i}" for i in C65.SY["ids"]} | {"itest"}
WEEK = P["days_per_week"][0] / P["days_per_week"][1]


def key(ch, name):
    path = os.path.join(ROOT, "companion", f"ch{ch:02d}", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)[name]["value"])


PLAN62 = key(62, "chain.length_days")
PLAN65 = key(65, "network.length_days_with_holds")
BASE = key(69, "cost.base_estimate_Mcu")
BUDGET = BASE + key(69, "cost.contingency.p80_Mcu")
DAY80 = c.read_json("companion/ch69/expected/valid.json")["conf_p80_rho0"]     # Chapter 69, day at 80 per cent
Q = P["promise_level"]


class Draw:
    """One set of random numbers, used again for every case, so that cases differ only by the change."""

    def __init__(self, n, seed):
        rng = np.random.default_rng(seed)
        self.n = n
        self.net = m.Net(c.M62C.TASKS)
        self.z = rng.standard_normal((n, len(self.net.dur)))
        self.common = rng.standard_normal((n, 1))
        self.ids = C65.SY["ids"]
        self.u65 = rng.random((n, len(self.ids), C65.RT["max_attempts"] - 1))
        rho = c.UNC["rho_base"]
        g, e = rng.standard_normal((n, 1)), rng.standard_normal((n, len(c.CBS["lines"])))
        self.zl = math.sqrt(rho) * g + math.sqrt(1.0 - rho) * e
        self.ur = {k: rng.random(n) for k in RK}
        self.zr = {k: rng.standard_normal(n) for k in RK}

    def install(self, corr=0.0, sd=1.0, dur=1.0, fixed=()):
        """Day on which the installation ends (Chapter 62's network, Chapter 69's lognormal durations)."""
        s = c.M62C.CH["dur_logsd"] * sd
        D = self.net.dur * dur * np.exp(s * (math.sqrt(corr) * self.common + math.sqrt(1.0 - corr) * self.z))
        for t in fixed:
            D[:, self.net.idx[t]] = self.net.dur[self.net.idx[t]] * dur
        return self.net.lengths(D)[0]

    def tests(self, dur=1.0, fail=1.0, holds=True):
        """Days from the accepted dossiers to the last accepted report (Chapter 65's network with repeats)."""
        net = m.Net(C65.system_tasks(with_holds=holds))
        D = np.tile(net.dur, (self.n, 1))
        rep = np.zeros(self.n)
        for j, i in enumerate(self.ids):
            q = min(0.95, C65.RT["q_fail"][i] * fail)
            k = np.cumprod(self.u65[:, j, :] < q, axis=1).sum(axis=1)
            d = C65.NW["test_days"][i]
            D[:, net.idx["test_" + i]] = d + k * (1.0 + C65.RT["rework_fraction"]) * d
            rep += k
        return dur * net.lengths(D)[0], rep

    def money(self, sd=1.0, prob=1.0, med=1.0):
        """Cost lines and the eight risks, one column each (Mcu)."""
        x = np.zeros(self.n)
        for j, (nm, v) in enumerate(c.CBS["lines"]):
            x += v * np.exp(c.UNC["line_log_sd"][j] * sd * self.zl[:, j])
        risks = {k: (self.ur[k] < min(1.0, p * prob)) * mm * med * np.exp(s * self.zr[k]) for k, (p, mm, s) in RK.items()}
        return MULT * x, risks


def q80(x):
    return float(np.quantile(x, Q))


def se80(x, b=20):
    return float(np.std([q80(y) for y in np.array_split(x, b)], ddof=1) / math.sqrt(b))


def over(t, day):
    return np.maximum(t - day, 0.0)


def link(p, rank_of):
    """The strongest link: the risk happens exactly in the share p of histories with the largest rank_of."""
    return rank_of > np.quantile(rank_of, 1.0 - p)


def least_spares(mu, target=0.05):
    """Smallest S with P(K >= S) <= target for a Poisson number K (Chapter 62's rule)."""
    n, term, cdf = 0, math.exp(-mu), 0.0
    while 1.0 - cdf > target:
        cdf += term
        n += 1
        term *= mu / n
    return n


def cases():
    d = Draw(int(P["mc_n"]), int(P["seed"]))
    t1 = d.install()
    t2, rep = d.tests()
    lines, risks = d.money()
    x = lines + sum(risks.values())
    o = {"n": d.n, "budget": BUDGET, "day80": DAY80, "base": BASE}
    ready, readyw = t1 + t2, t1 + WEEK * t2
    t1s = d.install(fixed=BUY)          # late equipment taken out: manufacture and shipping at their planned length
    t2n = d.tests(fail=0.0)[0]          # no test is repeated
    o["date"] = {k: {"mean": float(v.mean()), "p50": float(np.median(v)), "sd": float(v.std(ddof=1)), "p80": q80(v), "se": se80(v), "p_old": float((v <= DAY80).mean()), "min": float(v.min())}
                 for k, v in (("install", t1), ("tests", t2), ("ready", ready), ("ready_working", readyw), ("ready_corr", d.install(P["date_corr"]) + t2),
                              ("install_corr", d.install(P["date_corr"])), ("install_no_slip", t1s),
                              ("install_no_ground", d.install(fixed=("excavate", "foundation"))))}
    o["no_repeat"] = float((rep == 0).mean())
    o["p80_sum"] = o["date"]["install"]["p80"] + o["date"]["tests"]["p80"]
    o["p_p80_sum"] = float((ready <= o["p80_sum"]).mean())
    o["plan_sum"] = PLAN62 + PLAN65
    o["p_plan_sum"] = float((ready <= o["plan_sum"]).mean())
    new = o["date"]["ready"]["p80"]
    base80 = q80(x)
    o["p80_money"], o["p80_money_se"] = base80, se80(x)
    # Days late with one cause taken out at a time, and with both: only these days can carry the money of the two risks.
    late = {day: {"all": over(ready, v), "no_slip": over(t1s + t2, v), "no_rework": over(t1 + t2n, v), "neither": over(t1s + t2n, v)} for day, v in (("old", DAY80), ("new", new))}
    o["overlap"] = {day: {**{k: float(v.mean()) for k, v in w.items()}, **{"Mcu_" + k: IDLE * float((w["all"] - v).mean()) for k, v in w.items() if k != "all"}} for day, w in late.items()}
    empty = EMPTY * np.maximum(new - ready, 0.0)
    o["empty"] = {"days_new": float(np.maximum(new - ready, 0.0).mean()), "days_old": float(np.maximum(DAY80 - ready, 0.0).mean()), "Mcu_new": float(empty.mean()), "rate": EMPTY}
    rows = {"idle_install": x + IDLE * over(t1, DAY80), "idle_old_day": x + IDLE * late["old"]["all"], "idle_old_day_once": x + IDLE * late["old"]["neither"], "idle_old_day_working": x + IDLE * over(readyw, DAY80),
            "idle_new_day": x + IDLE * late["new"]["all"], "idle_empty_new_day": x + IDLE * late["new"]["all"] + empty, "idle_empty_new_day_once": x + IDLE * late["new"]["neither"] + empty,
            "no_slip": x - risks[SLIP], "no_rework": x - risks[REWORK], "no_both": x - risks[SLIP] - risks[REWORK]}
    rows["idle_and_lost_from_plan"] = x + (IDLE + LOST) * over(ready, PLAN62)
    rows["no_ground"] = x - risks[GROUND]
    o["money"] = {k: {"mean": float((v - x).mean()), "p80": q80(v) - base80, "p_budget": float((v <= base80).mean())} for k, v in rows.items()}
    o["days_late"] = {"install_422": float(over(t1, PLAN62).mean()), "old": float(over(ready, DAY80).mean()), "old_working": float(over(readyw, DAY80).mean()), "new": float(over(ready, new).mean()),
                      "own_plan": float(over(ready, o["plan_sum"]).mean()), "from_422": float(over(ready, PLAN62).mean())}
    o["late_given_late"] = float(over(ready, new).mean() / (ready > new).mean())
    o["idle"], o["lost"] = IDLE, LOST
    o["common_unit"] = {"days": o["days_late"]["old"], "Mcu": (IDLE + LOST) * o["days_late"]["old"], "pct_budget": 100 * (IDLE + LOST) * o["days_late"]["old"] / BUDGET}
    # the row with a common cause has a wide tail: more histories, in batches
    b = [d2.install(P["date_corr"]) + d2.tests()[0] for d2 in (Draw(int(P["mc_n"]), int(P["seed"]) + 10 + j) for j in range(int(P["corr_batches"])))]
    v = [q80(y) for y in b]
    o["ready_corr_large"] = {"n": d.n * len(b), "mean": float(np.mean([y.mean() for y in b])), "p80": float(np.mean(v)), "se": float(np.std(v, ddof=1) / math.sqrt(len(v))), "p_old": float(np.mean([(y <= DAY80).mean() for y in b]))}
    # three readings of "day": the network of tests counts working days (A-1285), Chapter 62 only says "day"
    o["day"] = {"one_kind": [o["date"]["ready"]["mean"], new], "installation_calendar": [o["date"]["ready_working"]["mean"], o["date"]["ready_working"]["p80"]], "both_working": [WEEK * o["date"]["ready"]["mean"], WEEK * new]}
    # clock: day zero is the start of writing the specification (Chapter 62)
    o["contract_day"] = PLAN62 - 365.0 * c.M62C.OPEN_YEARS
    o["pct_from_start"], o["pct_from_contract"] = 100 * (new - DAY80) / DAY80, 100 * (new - DAY80) / (DAY80 - o["contract_day"])
    # the fund of Chapter 68, if the end of life is fixed in the calendar
    WQ = c.read_json("companion/ch69/expected/whichquantity.json")
    pay = lambda years: m.sinking_over_liability(WQ["rate"], WQ["T"] - years) / m.sinking_over_liability(WQ["rate"], WQ["T"])
    gap69 = key(69, "sched.mean_length_days.lognormal") - PLAN62
    o["fund"] = {"stage_days": new - DAY80, "stage": pay((new - DAY80) / 365.0), "gap_days": gap69, "gap": pay(gap69 / 365.0), "ten_years": pay(10.0)}
    o["money_without_days"] = [k for k in RK if not data.reg("ds11.risk_map")[k] and k not in (REWORK, "price_spike")]
    o["lost_own_plan"] = LOST * o["days_late"]["own_plan"]
    o["lost_from_422"] = LOST * o["days_late"]["from_422"]
    # both promises together: independent, and with the strongest link of two risks to the days
    m2 = dict(risks)
    for nm, by in ((SLIP, t1), (REWORK, t2)):
        p, med, sd = RK[nm]
        m2[nm] = link(p, by + 1e-6 * d.common[:, 0]) * med * np.exp(sd * d.zr[nm])
    xl = lines + sum(m2.values())
    o["both"] = {"old_day": float(((ready <= DAY80) & (x <= base80)).mean()), "new_day": float(((ready <= new) & (x <= base80)).mean()), "new_day_linked": float(((ready <= new) & (xl <= q80(xl))).mean()),
                 "product": Q * Q, "low": 2 * Q - 1, "high": Q}
    o["one_crew"] = float(M65.list_schedule(C65.system_tasks(), 1, crew_names=CREW)[0])
    # one name, two values: the spares of twelve pumps, in one store and in three (Chapters 62 and 66)
    o["spares"] = {str(k): k * least_spares(1.08 / k) for k in (1, 3)}
    edges = np.arange(300.0, 861.0, 10.0)
    o["curves"] = {"t": (0.5 * (edges[1:] + edges[:-1])).tolist(), **{k: (np.histogram(v, edges)[0] / d.n * 100.0).tolist() for k, v in (("install", t1), ("ready", ready), ("working", readyw))}}
    return o


if __name__ == "__main__":
    o = cases()
    r = Report()
    r.line("DS-XI: one calendar and one budget (teaching values, all tag c; results m)")
    r.kv("histories", o["n"], "d")
    r.kv("promised day of Chapter 69 (80 per cent, independent durations)", o["day80"], ".1f", "d")
    r.kv("budget of Chapter 69 (base + contingency at 80 per cent)", o["budget"], ".3f", "Mcu")
    r.line()
    r.table(["event", "mean", "sd", "P50", "P80", "se", "P(day80)"], [[k, v["mean"], v["sd"], v["p50"], v["p80"], v["se"], v["p_old"]] for k, v in o["date"].items()], ["", ".1f", ".1f", ".1f", ".1f", ".2f", ".5f"])
    for k in ("p80_sum", "p_p80_sum", "plan_sum", "p_plan_sum", "no_repeat", "one_crew"):
        r.kv(k, o[k], ".4f")
    r.line()
    r.kv("budget at 80 per cent, this run", o["p80_money"], ".3f", "Mcu")
    r.kv("its standard error", o["p80_money_se"], ".3f", "Mcu")
    r.line("moves of the budget, Mcu, each change alone (P80 and mean)")
    r.table(["change", "mean", "P80", "P(old budget)"], [[k, v["mean"], v["p80"], v["p_budget"]] for k, v in o["money"].items()], ["", "+.4f", "+.4f", ".4f"])
    r.line("mean days after a named day")
    for k, v in o["days_late"].items():
        r.kv(k, v, ".2f", "d")
    for k in ("idle", "lost", "lost_own_plan", "lost_from_422"):
        r.kv(k, o[k], ".5f")
    r.kv("days late of a late history, new day", o["late_given_late"], ".1f", "d")
    r.line()
    r.line("what the two risks can share with the idle days (common part, at most)")
    r.table(["announced day", "all d", "no slip", "no rework", "neither", "Mcu both"], [[k, v["all"], v["no_slip"], v["no_rework"], v["neither"], v["Mcu_neither"]] for k, v in o["overlap"].items()], ["", ".1f", ".1f", ".1f", ".1f", ".4f"])
    r.kv("   old day: late equipment alone", o["overlap"]["old"]["Mcu_no_slip"], ".4f", "Mcu")
    r.kv("   old day: repeats alone", o["overlap"]["old"]["Mcu_no_rework"], ".4f", "Mcu")
    r.kv("empty finished building, new day", o["empty"]["days_new"], ".1f", "d")
    r.kv("   its cost", o["empty"]["Mcu_new"], ".4f", "Mcu")
    r.kv("common unit: days late with lost income", o["common_unit"]["Mcu"], ".3f", "Mcu")
    r.kv("   per cent of the budget", o["common_unit"]["pct_budget"], ".2f")
    v = o["ready_corr_large"]
    r.kv("ready with the common cause, histories", v["n"], "d")
    r.line(f"   mean {v['mean']:.1f} d, P80 {v['p80']:.2f} d, se {v['se']:.2f} d, P(day80) {v['p_old']:.4f}")
    for k, v in o["day"].items():
        r.line(f"reading of 'day', {k}: mean {v[0]:.1f} d, P80 {v[1]:.1f} d")
    r.kv("contract signed on day", o["contract_day"], ".0f", "d")
    r.line(f"date shift, clock from the specification: {o['pct_from_start']:.1f} %")
    r.line(f"date shift, clock from the contract: {o['pct_from_contract']:.1f} %")
    for k in ("gap", "stage", "ten_years"):
        r.kv(f"fund: payment ratio, {k}", o["fund"][k], ".5f")
    r.line("risks with money and no days:")
    r.line("   " + ", ".join(o["money_without_days"]))
    r.line()
    r.line("both promises kept")
    for k, v in o["both"].items():
        r.kv(k, v, ".4f")
    r.kv("spares of twelve pumps: one store / three stores", f"{o['spares']['1']} / {o['spares']['3']}")
    r.save("companion/ch69/expected/ds11_plan.txt")
    with open(os.path.join(ROOT, "companion", "ch69", "expected", "ds11_plan.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(o, fh, indent=1)
