r"""Lesson g-cost: a relative cost of a strategy.  Relative units (A-1347), NOT an estimate; Chapter 69 owns
estimating classes, contingency and discounting; only the present-value factor (1+r)^-T appears here."""
import common as c
import inventory as inv
import model as m
import plan

COST = plan.COST
GRID = c.A("deferral_grid")
RATES = [0.0, c.RATE24] + [x for x in (0.07, 0.08)]
S_PER_A = COST["surveillance_per_year"]


def work(t, **kw):
    return plan.strategy_cost(t, **kw)["work"]


def total_undiscounted(t, w0):
    return work(t) / w0 + S_PER_A * t


def total_pv(t, w0, rate):
    f = m.pv_factor(rate, t)
    surv = S_PER_A * (t if rate == 0.0 else (1.0 - f) / rate)
    return work(t) / w0 * f + surv


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson g-cost: relative cost of immediate and deferred dismantling")
    w0 = work(0.0)
    r.kv("labour rate per hour (relative)", COST["rate_per_h"], ".1f")
    r.kv("fixed fraction on top of work", COST["fixed_fraction"], ".2f")
    r.kv("surveillance per year (of immediate work)", S_PER_A, ".4f")
    r.kv("immediate work, relative units", w0, ".0f")
    st = plan.strategy_cost(0.0)
    r.kv("  labour share of work", st["labour"] / (st["labour"] + st["disposal"]), ".3f")
    r.kv("  disposal share of work", st["disposal"] / (st["labour"] + st["disposal"]), ".3f")
    r.line()
    rows = []
    for t in GRID:
        sc = plan.strategy_cost(t)
        rows.append([t, sc["labour"], sc["disposal"], sc["work"], sc["work"] / w0, S_PER_A * t, total_undiscounted(t, w0)])
    r.table(["T a", "labour", "disposal", "work", "work/imm", "surv", "total/imm"], rows,
            [".0f", ".0f", ".0f", ".0f", ".4f", ".3f", ".4f"])
    r.line()
    rows = []
    for t in GRID:
        rows.append([t] + [total_pv(t, w0, rt) for rt in RATES])
    r.table(["T a"] + [f"r={rt:g}" for rt in RATES], rows, [".0f"] + [".4f"] * len(RATES))
    r.line()
    for rt in RATES:
        best = min(GRID, key=lambda t: total_pv(t, w0, rt))
        r.kv(f"cheapest deferral on the grid at r={rt:g}", best, ".0f", "a")
    r.line()
    rows = []
    for nm, L in plan.CONC_RELAX.items():
        rows.append([nm, L, work(0.0, relax_cm=L), work(0.0, relax_cm=L) / w0, work(30.0, relax_cm=L) / work(0.0, relax_cm=L)])
    r.table(["concrete length", "L cm", "work imm", "vs base", "work30/work0"], rows, ["s", ".2f", ".0f", ".3f", ".3f"])
    r.line()
    # the staircase: where work changes class, on a 0.5 a scan
    ts = [0.5 * k for k in range(0, 301)]
    ws = [work(t) for t in ts]
    steps = [(ts[i], ws[i - 1], ws[i]) for i in range(1, len(ts)) if abs(ws[i] - ws[i - 1]) > 0.02 * w0]
    r.line("work steps above 2 percent of immediate work (0.5 a scan to 150 a)")
    def who(t):
        a, b = plan.streams(t - 0.5), plan.streams(t)
        return ",".join(x["name"] for x, y in zip(a, b) if (x["class"], x["class_g"]) != (y["class"], y["class_g"]))
    r.table(["at a", "work before", "work after", "stream"], [list(x) + [who(x[0])] for x in steps], [".1f", ".0f", ".0f", "s"])
    tot = [(total_undiscounted(t, w0), t) for t in ts]
    r.kv("minimum of total/imm on the scan", min(tot)[0], ".4f")
    r.kv("  reached at", min(tot)[1], ".1f", "a")
    d = (ws[ts.index(30.0)] - ws[ts.index(20.0)]) / w0 / 10.0
    r.kv("slope dW/dT between 20 and 30 a", d, ".5f", "1/a")
    r.kv("slope between 30 and 50 a", (ws[ts.index(50.0)] - ws[ts.index(30.0)]) / w0 / 20.0, ".5f", "1/a")
    r.kv("surveillance slope s", S_PER_A, ".5f", "1/a")
    r.line()
    r.line("MAIN FORM (no classes): hours and disposal grow with a power of S")
    p0 = plan.smooth_parts(plan.streams(0.0))
    ws0 = plan.smooth_work(plan.streams(0.0))
    r.kv("cost at the end, relative units", ws0, ".0f")
    con = [s for s in plan.streams(0.0) if s["name"] == "concrete"]
    r.kv("  hours share, disposal share", f"{p0[0] / sum(p0):.3f}, {p0[1] / sum(p0):.3f}")
    r.kv("  share of the concrete", plan.smooth_work(con) / ws0, ".3f")
    r.kv("  share of the concrete, classes", sum(plan.cost_immediate_parts(con)) / (st["labour"] + st["disposal"]), ".3f")
    rows = []
    for t in (0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 100):
        w = plan.smooth_work(plan.streams(float(t))) / ws0
        rows.append([t, w, w + S_PER_A * t, w * m.pv_factor(c.RATE24, t) + S_PER_A * (1 - m.pv_factor(c.RATE24, t)) / c.RATE24, work(float(t)) / w0])
    r.table(["T a", "smooth", "+ care", "r=0.05", "classes"], rows, [".0f"] + [".4f"] * 4)
    tt = [(plan.smooth_work(plan.streams(t)) / ws0 + S_PER_A * t, t) for t in ts]
    r.kv("smooth, r = 0: smallest sum", min(tt)[0], ".4f")
    r.kv("  reached at", min(tt)[1], ".1f", "a")
    rows = []
    for t in (0.0, 30.0):
        for s in plan.streams(t):
            a, b = plan.smooth_parts([s])
            rows.append([t, s["name"], s["S"], s["S_gamma"], s["mass_kg"] / 1000, s["volume_m3"], a, b, 100 * 1.25 * (a + b) / ws0])
    r.table(["T a", "stream", "S", "S gamma", "t", "m3", "hours", "disp", "%"], rows, [".0f", "s", ".2e", ".2e", ".2f", ".2f", ".0f", ".0f", ".1f"])
    c.save(r, "l_cost")
