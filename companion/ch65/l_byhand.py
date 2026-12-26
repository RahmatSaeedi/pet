r"""Numbers of the lessons of Chapter 65 that are calculated by hand in the text (A-1280, A-1281, A-1285,
A-1286, A-1289, A-1296 ... A-1299).  Raw strings only."""
import itertools
import math
import random

import common as c
import model as m
from l_daybyday import walk
from common import Rep as Report

J, SM, LK, NW, RT, FL, PN, PZ = (c.A(k) for k in ("joint", "small", "look", "network", "retest", "flow", "panel", "puzzle"))
SEED = c.MC["seed"]


def joint(r):
    a, b, mm, p0 = J["pump_a"], J["pipe_a"], J["machine_a"], J["p0_bar"]
    r.line("the pump and the machine (bar, flows in 100 L/min)")
    q1 = math.sqrt(p0 / (a + b))
    q2 = math.sqrt(p0 / (a + b + mm))
    r.kv("own test, open return", 100 * q1, ".1f", "L/min")
    r.kv("with the machine", 100 * q2, ".1f", "L/min")
    q = J["need_l_min"] / 100
    r.kv("machine and pipes need at 80 L/min", (b + mm) * q * q, ".2f", "bar")
    r.kv("pump gives at 80 L/min", p0 - a * q * q, ".2f", "bar")
    r.kv("largest machine loss coefficient for 80 L/min", p0 / q ** 2 - a - b, ".3f")
    # second user in parallel with the machine: flows q1 = x/sqrt(mm), q2 = x/sqrt(cooler)
    k = J["cooler_a"]
    g = 1 / math.sqrt(mm) + 1 / math.sqrt(k)
    tot = math.sqrt(p0 / (a + b + 1 / g ** 2))
    r.kv("machine flow when the air cooler is open too", 100 * tot / g / math.sqrt(mm), ".1f", "L/min")


def counts(r):
    n, e = len(c.SY["ids"]), len(c.SY["supplies"])
    r.line()
    r.kv("campus: systems, feeds, pairs", f"{n}, {e}, {n * (n - 1) // 2}")
    for p in (0.97, 0.99):
        r.kv(f"  all {e} interfaces good at {p} each", p ** e, ".3f")
    r.kv("  p each for 90 % over all", 0.9 ** (1 / e), ".4f")


def blame(r):
    r.line()
    for qs, qc in ((0.1, 0.1), (0.2, 0.05), (0.05, 0.2)):
        r.kv(f"blame on the supplier, qs {qs}, qc {qc}", qs / (qs + qc - qs * qc), ".4f")
    qs = qc = 0.1
    qj = 0.3
    al = 1 - (1 - qs) * (1 - qc) * (1 - qj)
    r.kv("with an interface fault 0.3: any fault", al, ".4f")
    r.kv("  exactly one of the three, given a failure", ((qs * .9 * .7) + (.9 * qc * .7) + (.81 * qj)) / al, ".4f")


def small_tasks():
    return [(k, d, SM["needs"].get(k, [])) for k, d in SM["days"].items()]


def crews(r):
    r.line()
    r.line("seven tests by hand")
    T = small_tasks()
    names = [t[0] for t in T]
    res, L, _ = m.cpm(T)
    r.kv("longest chain", L, ".0f", "d")
    r.kv("work", sum(t[1] for t in T), ".0f", "crew-days")
    tail = {k: L - res[k]["LS"] for k in names}
    r.line("  tail incl. own duration: " + " ".join(f"{k}:{tail[k]:.0f}" for k in names))
    out = {}
    for R in SM["crews"]:
        rule = m.list_schedule(T, R, priority=tail)
        lens = {}
        for perm in itertools.permutations(names):
            pr = {k: len(names) - i for i, k in enumerate(perm)}
            z = m.list_schedule(T, R, priority=pr)
            lens.setdefault(z[0], (perm, z[1]))
        r.kv(f"crews {R}: rule / best / worst of 5040 lists", f"{rule[0]:.0f} / {min(lens):.0f} / {max(lens):.0f}")
        r.line("   rule starts " + " ".join(f"{k}:{rule[1][k]:.0f}" for k in names))
        w = lens[max(lens)]
        r.line("   worst starts " + " ".join(f"{k}:{w[1][k]:.0f}" for k in names))
        out[R] = (rule[0], min(lens), max(lens))
    n2 = c.system_tasks()
    crew = {t[0] for t in n2 if t[0].startswith("test_") or t[0] == "itest"}
    rank = m.chain_lengths(n2)
    for R in (1, 2, 3):
        a, b = m.list_schedule(n2, R, crew_names=crew), walk(n2, R, rank, crew)
        r.kv(f"twelve-system network, {R} crew(s), rule / day by day", f"{a[0]:.0f} / {b[0]:.0f}")
        assert a[1] == b[1] and not b[2]
    a = m.list_schedule(n2, 1, crew_names=crew)[1]
    r.line("   one crew: test starts " + " ".join(f"{k[5:] if k != 'itest' else k}:{a[k]:.0f}" for k in sorted(crew, key=a.get)))
    return out


def loops(r):
    r.line()
    d, q, rf = 14, 0.30, 0.5
    r.line("one test that may fail: d = 14, q = 0.3, repair half a test")
    r.kv("mean", m.expected_duration(d, q, rf), ".2f", "d")
    r.kv("sd", math.sqrt(m.var_duration(d, q, rf)), ".2f", "d")
    for k in range(4):
        r.kv(f"  {k} failures: {d + 21 * k} d", q ** k * (1 - q), ".4f")
    r.kv("P(more than 40 d)", q ** 2, ".3f")
    ch = ["HV", "IL", "CY", "TL", "HC"]
    qa = 0.2
    D = [SM["days"][k] for k in ch]
    r.kv("chain of five, planned", sum(D), ".0f", "d")
    r.kv("  chance none fails, q = 0.2", (1 - qa) ** 5, ".4f")
    r.kv("  mean", sum(m.expected_duration(x, qa, rf) for x in D), ".2f", "d")
    r.kv("  sd", math.sqrt(sum(m.var_duration(x, qa, rf) for x in D)), ".2f", "d")
    # two tests side by side, 10 d each, q = 0.3, repeat costs 15 d: mean of the later one
    p = lambda k: q ** k * (1 - q)
    e = sum(p(i) * p(j) * (10 + 15 * max(i, j)) for i in range(60) for j in range(60))
    r.kv("two side by side, mean of each", 10 + 15 * q / (1 - q), ".2f", "d")
    r.kv("two side by side, mean of the later one", e, ".2f", "d")
    r.kv("  closed form", 10 + 15 * (2 * q / (1 - q) - q * q / (1 - q * q)), ".2f", "d")
    # the later one, counted: at least k failures of the later test, k = 1, 2, ...
    late = [1 - (1 - q ** k) ** 2 for k in range(1, 60)]
    r.line("  later test repeated at least k times: " + " ".join(f"{x:.3f}" for x in late[:5]) + f"; sum {sum(late):.3f}")
    r.kv("seven of ten passed: chance to pass between", f"{1 - m.cp_upper(3, 10, 0.95):.3f} and {m.cp_upper(7, 10, 0.95):.3f}")
    rng = random.Random(SEED)
    n = 200000
    xs = sorted(sum(m.sample_duration(rng, y, qa, rf, 99) for y in D) for _ in range(n))
    mu = sum(xs) / n
    r.kv("chain simulated: mean", mu, ".3f", "d")
    r.kv("  se", math.sqrt(sum((x - mu) ** 2 for x in xs) / (n - 1) / n), ".3f", "d")
    r.kv("  chance not later than the mean", sum(x <= 1.375 * sum(D) for x in xs) / n, ".3f")
    r.kv("  day reached in 90 % of the cases", xs[int(0.9 * n)], ".1f", "d")


def flow(r):
    r.line()
    lam, tau, cap = FL["lambda0_per_week"], FL["tau_weeks"], FL["capacity_per_week"]
    r.line("open items, expected numbers")
    N = 0.0
    for k in range(1, 15):
        a = m.flow_arrivals_expected(lam, tau, k)
        x = min(cap, N + a)
        N = N + a - x
        r.line(f"  week {k:2d}: new {a:5.1f}  closed {x:4.1f}  open {N:5.1f}")
    r.kv("peak week / size", f"{m.peak_time(lam, tau, cap):.2f} / {m.peak_backlog(lam, tau, cap):.2f}")
    for cp in (6, 9, 12, 18):
        r.kv(f"capacity {cp}: empty after / peak / N0/c", f"{m.clearing_time(lam, tau, cp):.1f} / {m.peak_backlog(lam, tau, cp):.1f} / {lam * tau / cp:.1f}")
    for w in (4, 8):                                     # capacity doubled from the end of week w
        N = 0.0
        for k in range(1, 40):
            a = m.flow_arrivals_expected(lam, tau, k)
            N = max(0.0, N + a - (cap if k <= w else 2 * cap))
            if k > w and N < 0.5:
                break
        r.kv(f"capacity doubled after week {w}: list empty in week", k)
    T = m.clearing_time(lam, tau, cap)
    A = lam * tau * (T - tau * (1 - math.exp(-T / tau))) - cap * T * T / 2
    Dn = lam * tau * (1 - math.exp(-T / tau))
    r.kv("mean waiting of an item until the list is empty (area / items)", A / Dn, ".2f", "weeks")
    r.kv("  mean number open over that time", A / T, ".2f")
    r.kv("  items found until then", Dn, ".1f")


def score(r):
    r.line()
    S = sum(PZ["scores"]) / 8
    r.kv("missing points of eight equal rows", 8 * (100 - S), ".0f")
    for w in (0.05, 0.08, 1 / 8, 0.16):
        r.kv(f"lowest score a row of weight {w:.3f} can have at total 92", max(0.0, 100 - (100 - S) / w), ".1f")
    r.line("gate at 80, one reading with sd 4")
    for t in (75, 78, 82, 85, 90):
        r.kv(f"  true {t}: chance to be read >= 80", 1 - m.Phi((80 - t) / 4), ".3f")
    a = 1 - m.Phi((80 - 85) / 4)
    for k in (1, 2, 4, 8):
        r.kv(f"  {k} gates, all true 85: turned back", 1 - a ** k, ".3f")


def raters(r):
    r.line()
    sn, sb, ss, up = PN["sigma_rater"], PN["sigma_bias"], PN["sigma_shared"], PN["shared_mean"]
    for n in (1, 5, 20, 100):
        r.kv(f"judges {n}: se without / with shared error", f"{math.sqrt((sn**2+sb**2)/n):.2f} / {math.sqrt((sn**2+sb**2)/n+ss**2):.2f}")
        r.kv("   true 70 passes 75, without / with", f"{m.p_panel_passes(70, 75, n, sn, sb):.4f} / {m.p_panel_passes(70, 75, n, sn, sb, ss, up):.4f}")
    r.kv("floor of the chance, any number", 1 - m.Phi((5 - up) / ss), ".4f")
    r.kv("  the same if the shared error had mean zero", 1 - m.Phi(5 / ss), ".4f")


def look(r):
    r.line()
    p, s, cr, lt = LK["p_ready"], LK["sensitivity"], LK["repair_loss"], c.DC["loss_ratio_per_week"] * c.DC["cycle_weeks"]
    go = 1 - p
    lk = lt + (1 - p) * ((1 - s) + s * cr)
    bl = lt + 1 - LK["blind_after"]
    r.line("start now / look and repair what is found / repair without looking (units of a premature start)")
    r.kv("losses", f"{go:.3f} / {lk:.4f} / {bl:.3f}")
    r.kv("look, and start whatever it says", lt + go, ".3f")
    pc = p + (1 - p) * (1 - s)
    clean = p / pc
    r.kv("chance of a clean look, readiness after it", f"{pc:.3f}, {clean:.4f}")
    r.kv("break-even chance of not being ready", lt / (s * (1 - cr)), ".4f")
    r.kv("second look after a clean first one", lt + (1 - clean) * ((1 - s) + s * cr), ".4f")
    r.kv("  against starting then", 1 - clean, ".4f")
    r.kv("  second look that sees only what the first saw", lt + 1 - clean, ".4f")
    r.line("delay loss per week; break-even chance of not ready")
    for x in (0.005, 0.01, 0.02, 0.05, 0.10, 0.20):
        r.kv(f"  {x}", 3 * x / (s * (1 - cr)), ".4f")
    f = 0.10
    r.kv("false alarm 0.10: look", lt + (1 - p) * ((1 - s) + s * cr) + p * f * cr, ".4f")
    rng = random.Random(SEED)
    n = LK["hist_n"]
    a = b = a2 = b2 = 0.0
    for _ in range(n):
        ready = rng.random() < p
        x = 0.0 if ready else 1.0
        y = lt + (0.0 if ready else (cr if rng.random() < s else 1.0))
        a, b, a2, b2 = a + x, b + y, a2 + x * x, b2 + y * y
    r.kv("simulated: start now", f"{a/n:.4f} +- {math.sqrt((a2/n-(a/n)**2)/n):.4f}")
    r.kv("simulated: look first", f"{b/n:.4f} +- {math.sqrt((b2/n-(b/n)**2)/n):.4f}")


def evid(r):
    r.line()
    e = c.EV["items"]
    single = [v[0] for v in c.EV["covers"].values() if len(v) == 1]
    P = math.prod(1 - e[k] for k in single)
    r.kv("the only item of some requirement", single)
    r.kv("all requirements covered = these all valid", P, ".5f")
    q = 0.04
    r.kv("new common cause 0.05 on top", 0.95 * P, ".5f")
    r.kv("same item chances, but 0.04 of each is common", P / (1 - q) ** (len(single) - 1), ".4f")
    r.kv("one requirement, two items 0.1 each: uncovered, independent", 0.01, ".4f")
    r.kv("  the same items, 0.04 common", q + (1 - q) * ((0.1 - q) / (1 - q)) ** 2, ".4f")


def valid(r):
    r.line()
    rate = {"QC": 0.01, "HV": 0.06, "CY": 0.02}
    d = {"QC": 5, "HV": 5, "CY": 10}
    r.line("three tests in one row: expected number out of date, all six orders")
    for o in itertools.permutations(rate):
        age = m.lane_ages(o, d, None)
        r.line("  " + " ".join(o) + "  ages " + " ".join(f"{age[k]:.0f}" for k in o) + f"  {sum(1 - math.exp(-rate[k] * age[k]) for k in o):.4f}   linear {sum(rate[k] * age[k] for k in o):.3f}")
    r.kv("ten weeks at 0.06", 1 - math.exp(-0.6), ".3f")
    r.kv("weeks until 10 %", math.log(1 / 0.9) / 0.06, ".2f")
    rt, du = c.VA["change_rate_per_week"], c.VA["duration_days"]
    sm = m.smith_order(list(rt), rt, du)
    r.kv("seven systems: order", " ".join(sm))
    r.kv("  best / listed / reversed", f"{m.expected_invalid(sm, rt, du):.4f} / {m.expected_invalid(list(rt), rt, du):.4f} / {m.expected_invalid(sm[::-1], rt, du):.4f}")


def runs(r):
    r.line()
    for p in (0.02, 0.1, 0.2, 0.3):
        r.kv(f"p {p}: three good in a row / mean number of batches", f"{(1-p)**3:.3f} / {m.expected_batches_to_run(p, 3):.2f}")
    r.kv("largest p that still gives three good with 5 %", 1 - 0.05 ** (1 / 3), ".4f")
    for b in (0.2, 0.1, 0.05):
        r.kv(f"bound {b}: good batches needed", math.ceil(math.log(0.05) / math.log(1 - b)))
    r.kv("59 batches at 3 a week", 59 / 3, ".2f", "weeks")
    r.kv("p 0.05 / 0.01: 59 good in a row", f"{0.95 ** 59:.3f} / {0.99 ** 59:.3f}")
    # number NOT fixed beforehand: p = 0.63, look for three good in a row anywhere in the first k batches
    p = 0.63
    for k in (3, 10, 20):
        st = [1.0, 0.0, 0.0, 0.0]
        for _ in range(k):
            s = 1 - p
            st = [p * (st[0] + st[1] + st[2]), s * st[0], s * st[1], st[3] + s * st[2]]
        r.kv(f"p 0.63: three good in a row somewhere in {k} batches", st[3], ".3f")
    r.kv("two independent statements at 5 %: at least one wrong", 1 - 0.95 ** 2, ".4f")


def main():
    r = Report()
    for f in (joint, counts, blame, crews, loops, flow, score, raters, look, evid, valid, runs):
        f(r)
    if __name__ == "__main__":
        r.save(c.out("l_byhand"))


if __name__ == "__main__":
    main()
