r"""Numbers of the Chapter 58 lessons, one output file per lesson (expected/l_*.txt).
Raw strings only.  Run from the project root: python -X utf8 companion/ch58/lessons.py"""
import math
import random

import common as c
import model as m
from homayoun.report import Report

lam = c.LAM_F


def head(t):
    r = Report()
    r.line(t)
    return r


def line():
    r = head("One batch from the end of bombardment (10:00) to the campus door")
    B, t = c.BL, 0.0
    rows = []
    for n, d in zip(B["stage_names"], B["stage_min"]):
        a0, a1 = c.batch_activity(t), c.batch_activity(t + d)
        rows.append([n, d, f"{10 + int(t + d) // 60}:{int(t + d) % 60:02d}", a1 / 1000, 100 * m.wait_cost(lam, d), 100 * (m.surv(t, lam) - m.surv(t + d, lam))])
        t += d
    r.table(["stage", "min", "clock", "GBq at end", "loss % stage", "loss % start"], rows, ["s", ".0f", "s", ".2f", ".2f", ".2f"])
    r.kv("lambda", lam, ".6f", "1/min")
    r.kv("half-life", math.log(2) / lam, ".2f", "min")
    r.kv("cost of the next minute", 100 * m.minute_cost(lam), ".4f", "%")
    r.kv("decay to the door", m.surv(t, lam), ".4f")
    r.kv("yield without decay", c.YDC, ".4f")
    r.kv("GBq at the end of synthesis", c.batch_activity(35) / 1000, ".2f")
    r.kv("GBq at the door", c.batch_activity(t) / 1000, ".2f")
    r.kv("MBq of one minute at the door", c.batch_activity(t) * lam, ".0f")
    for d in (4, 10, 26):
        r.kv(f"gain at the door if {d} min are saved", 100 * (math.exp(lam * d) - 1), ".2f", "%")
    for n in ("C-11", "Ga-68", "F-18", "Cu-64", "Lu-177"):
        r.kv(f"cost of one minute, {n}", 100 * m.minute_cost(c.lam(n)), ".4f", "%")
    d14 = 14 * 1440
    r.kv("14 days in half-lives", d14 * lam / math.log(2), ".1f")
    r.kv("share left after 14 days", m.surv(d14, lam), ".2e")
    r.kv("atoms in 400 MBq", 400e6 / (lam / 60), ".3e")
    T = c.TL
    tt = sum(T["stage_min"])
    r.line("longer chain of the exercise (A-1140):")
    r.kv("minutes, survival", f"{tt:.0f}, {m.surv(tt, lam):.4f}")
    r.kv("start for 400 MBq, efficiency 0.55", m.eob_activity_needed(T["A_door_MBq"], tt, lam, T["process_eff"]), ".0f", "MBq")
    r.save(c.out("l_line"))


def people():
    r = head("People as particle source; the chance of one open step")
    V, n_h = 54.0, 30.0
    Q = V * n_h / 3600
    r.kv("room 18 m2 x 3 m, 30 changes per h: Q", Q, ".3f", "m3/s")
    P, S = c.PEO, c.SET
    for k in (1, 2, 3, 4):
        C = k * P["emit_work_per_s"] / Q
        x = C * P_v() * S["opening_m2"] * S["open_s"]
        r.line(f"  {k} working: C {C:.3e} /m3; on the opening {x:.4f}; p {x * S['germ_share']:.5f}")
    C = 3 * P["emit_rest_per_s"] / Q
    r.kv("3 people at rest: C", C, ".3e", "/m3")
    r.kv("replacement time V/Q", V / Q, ".0f", "s")
    x = 3 * P["emit_work_per_s"] / Q * P_v() * S["opening_m2"] * S["open_s"]
    r.kv("chance of at least one particle on the opening", 1 - math.exp(-x), ".3f")
    r.kv("sphere of unit density that settles at 2 mm/s", next(d / 100 for d in range(10, 2000) if m.stokes_speed(d * 1e-8) >= P_v()), ".2f", "um")
    r.kv("0.5 um settles slower by the factor", P_v() / m.stokes_speed(0.5e-6), ".0f")
    r.kv("people at 2e5 per m3", m.max_people(P["C_target_per_m3"], Q, P["emit_work_per_s"]), ".2f")
    r.save(c.out("l_people"))


def P_v():
    return c.MON["v_dep_m_s"]


def steps():
    r = head("Every open step is a chance")
    I = c.INT
    p, n1, n2 = I["p_per_intervention"], I["n_open"], I["n_closed"]
    a, b = m.p_any(n1, p), m.p_any(n2, p)
    r.kv("14 steps, exact and n p", f"{a:.5f}, {n1 * p:.5f}")
    r.kv("3 steps, exact and n p", f"{b:.6f}, {n2 * p:.5f}")
    r.kv("ratio", a / b, ".2f")
    r.kv("batches per year, 700", f"{700 * a:.1f}, {700 * b:.1f}")
    q, pc = I["q_common"], I["p_common"]
    A, B = m.p_any(n1, pc), m.p_any(n2, pc)
    r.kv("bad day p 0.02: 14 and 3 steps", f"{A:.4f}, {B:.4f}")
    ma, mb = (1 - q) * a + q * A, (1 - q) * b + q * B
    r.kv("mixture q 0.05: 14 and 3 steps", f"{ma:.4f}, {mb:.4f}")
    r.kv("ratio of the mixtures", ma / mb, ".2f")
    pm = (1 - q) * p + q * pc
    r.kv("mean p of the mixture", pm, ".4f")
    r.kv("independent steps with that mean p", m.p_any(n1, pm), ".4f")
    r.kv("day that always contaminates, q 0.05", f"{(1 - q) * a + q:.4f}, {(1 - q) * b + q:.4f}, ratio {((1 - q) * a + q) / ((1 - q) * b + q):.2f}")
    for pp in (0.0002, 0.002, 0.02, 0.2):
        r.line(f"  p {pp}: {m.p_any(n1, pp):.4f} {m.p_any(n2, pp):.4f} ratio {m.p_any(n1, pp) / m.p_any(n2, pp):.2f}")
    r.save(c.out("l_steps"))
    c.publish(mix_open=ma, mix_closed=mb)


def costs():
    r = head("Two costs of one manipulation")
    E, I = c.EXP, c.INT
    k = m.kerma_rate(c.GAMMA_F18, E["A_handled_MBq"], E["d_open_m"])
    d = k * E["t_manip_s"] / 3600
    T = math.exp(-c.MU_PB * E["pot_Pb_mm"] / 10)
    r.kv("kerma rate at 0.30 m", k, ".0f", "uGy/h")
    r.kv("one step of 45 s, bare", d, ".1f", "uGy")
    r.kv("uncollided through 10 mm Pb", T, ".4f")
    r.kv("one step, pot, uncollided only", d * T, ".1f", "uGy")
    p = I["p_per_intervention"]
    r.table(["way", "steps", "mGy per batch", "per 1000"],
            [["bare, 14 steps", 14, 14 * d / 1000, 1000 * m.p_any(14, p)],
             ["pot, 14 steps", 14, 14 * d * T / 1000, 1000 * m.p_any(14, p)],
             ["half the area", 14, 14 * d / 1000, 1000 * m.p_any(14, p / 2)],
             ["bare, 3 steps", 3, 3 * d / 1000, 1000 * m.p_any(3, p)],
             ["pot, 3 steps", 3, 3 * d * T / 1000, 1000 * m.p_any(3, p)],
             ["pot, 18 steps", 18, 18 * d * T / 1000, 1000 * m.p_any(18, p)]], ["s", "d", ".3f", ".2f"])
    r.kv("0.6 m instead of 0.3 m, one step", d / 4, ".1f", "uGy")
    r.save(c.out("l_costs"))


def iso():
    r = head("What a pressure test of the isolator can not see")
    I = c.ISO
    pabs, ts = I["p_atm_Pa"] + I["p_test_Pa"], I["hold_min"] * 60
    dth = m.thermal_dp(pabs, I["dT_K"], I["T_K"])
    r.kv("drift of 0.1 K", dth, ".2f", "Pa")
    for nm, dp in (("gauge step 0.5 Pa", I["resolution_Pa"]), ("drift", dth)):
        q = m.leak_equivalent_of_dp(dp, pabs, I["V_m3"], ts)
        r.kv(f"{nm}: flow and hole", f"{q * 3.6e6:.3f} L/h, {1e6 * m.hole_diameter(q, I['p_test_Pa'], I['Cd'], I['rho_air_kg_m3']):.1f} um")
    dh = m.hole_diameter(m.leak_equivalent_of_dp(dth, pabs, I["V_m3"], ts), I["p_test_Pa"], I["Cd"], I["rho_air_kg_m3"])
    Q10 = m.hole_flow(dh, 10.0, I["Cd"], I["rho_air_kg_m3"])
    C = 3 * c.PEO["emit_work_per_s"] / 0.45
    r.kv("through that hole at 10 Pa", Q10 * 3.6e6, ".3f", "L/h")
    r.kv("room particles drawn in per hour", Q10 * 3600 * C, ".1f")
    r.kv("of them with living germs", Q10 * 3600 * C * c.SET["germ_share"], ".3f")
    r.kv("hours per germ carrier", 1 / (Q10 * 3600 * C * c.SET["germ_share"]), ".1f", "h")
    r.kv("drift for 0.01 K, hole", f"{dth / 10:.2f} Pa, {1e6 * dh / math.sqrt(10):.1f} um")
    r.kv("hole over a 1 um germ", dh * 1e6, ".0f")
    r.save(c.out("l_iso"))


def filt():
    r = head("Filter: survivors, what comes after it, and the wet-filter test")
    F, p = c.FLT, c.INT["p_per_intervention"]
    N0 = F["bioburden_per_mL"] * F["V_mL"]
    r.kv("units before the filter", N0, ".0f")
    rows = []
    for L in F["LRV"]:
        s = N0 * 10 ** (-L)
        ps = -math.expm1(-s)
        rows.append([L, s, 1000 * ps, 1000 * (1 - (1 - ps) * (1 - m.p_any(14, p))), 1000 * (1 - (1 - ps) * (1 - m.p_any(3, p)))])
    r.table(["LRV", "mean survivors", "filter /1000", "with 14 after", "with 3 after"], rows, [".0f", ".1e", ".3f", ".2f", ".2f"])
    r.kv("holdup share", 100 * F["holdup_mL"] / F["V_mL"], ".0f", "%")
    g = c.POR["gamma_N_m"]
    for d in c.POR["d_um"]:
        r.kv(f"opening pressure, {d:g} um", 4 * g / (d * 1e-6) / 1000, ".1f", "kPa")
    r.save(c.out("l_filter"))


def sample():
    r = head("Sterility sample")
    S = c.STE
    f = S["sample_mL"] / S["batch_mL"]
    r.kv("share of the batch in the sample", f, ".3f")
    r.table(["N", "exact", "exp form"], [[n, 1 - (1 - f) ** n, 1 - math.exp(-n * f)] for n in (1, 2, 5, 10, 20, 50, 100)], ["d", ".4f", ".4f"])
    r.kv("N seen with 95 %", math.log(0.05) / math.log(1 - f), ".1f")
    r.kv("share needed to see one with 95 %", 0.95, ".2f")
    r.kv("sample 1 mL: one unit seen", 0.1, ".2f")
    r.save(c.out("l_test"))


def zero():
    r = head("No growth: what it bounds")
    a = c.STE["alpha"]
    r.table(["n", "bound %", "3/n %"], [[n, 100 * m.zero_failure_bound(n, a), 300 / n] for n in (1, 3, 10, 30, 59, 100, 299, 700, 3000)], ["d", ".3f", ".3f"])
    f = c.STE["sample_mL"] / c.STE["batch_mL"]
    P = m.p_any(14, c.INT["p_per_intervention"])
    nI = c.IMI["n_batches"]
    r.kv("100 imitated batches: bound", 100 * m.zero_failure_bound(nI, a), ".2f", "%")
    r.kv("700 tests, one unit each: bound", 100 * m.zero_failure_bound(700, a) / f, ".1f", "%")
    r.kv("imitated batches worth of 700 tests", 700 * f, ".0f")
    r.kv("chance of no growth in 100 imitations", (1 - P) ** nI, ".3f")
    r.kv("contaminated batches a year", 700 * P, ".1f")
    r.kv("positive tests expected in a year", 700 * P * f, ".2f")
    r.kv("  same, if 7 of 10 units grow", (1 - 0.7 * P) ** nI, ".3f")
    r.kv("chance that no test of a year is positive", (1 - P * f) ** 700, ".3f")
    r.kv("three runs all good if rate is 0.3", 0.7 ** 3, ".3f")
    r.kv("three runs all good if rate is 0.0276", (1 - P) ** 3, ".3f")
    r.table(["rate", "3 runs all clean %", "59 runs all clean %"], [[q, 100 * (1 - q) ** 3, 100 * (1 - q) ** 59] for q in (.01, .05, .1, .3, .5)], [".2f", ".1f", ".1f"])
    r.save(c.out("l_zero"))
    c.publish(silent_year=(1 - P * f) ** 700, imit_bound=m.zero_failure_bound(nI, a))


def qcflow():
    r = head("Order of the release tests")
    T = c.tasks_dict()
    cp, tail = m.critical_path(T)
    cap2 = dict(c.CAPQ, op=2)
    s1, s2 = m.list_schedule(T, c.CAPQ), m.list_schedule(T, cap2)
    m1, m2 = max(e for _, e in s1.values()), max(e for _, e in s2.values())
    r.kv("sum of all minutes", sum(v[1] for v in T.values()), ".0f")
    r.kv("sum of operator minutes", sum(v[1] for v in T.values() if v[0] == "op"), ".0f")
    r.kv("critical path", cp, ".0f", "min")
    r.kv("one operator, two operators", f"{m1:.0f}, {m2:.0f}", "", "min")
    for n in sorted(T, key=lambda k: s1[k][0]):
        r.line(f"  {n:<12} {T[n][0]:<7} {s1[n][0]:4.0f} {s1[n][1]:4.0f}")
    r.line("one task shorter by 3 min (floor 1 min): one operator, two operators")
    for n in ("rcp_run", "gc_run", "endo_read", "endo_prep", "sample", "filter_test", "id_wait"):
        U = dict(T)
        U[n] = (T[n][0], max(1.0, T[n][1] - 3), T[n][2], T[n][3])
        r.line(f"  {n:<12} {m.best_single_operator(U)[0]:4.0f} {max(e for _, e in m.list_schedule(U, cap2).values()):4.0f}")
    fr = [r0 for r0 in T if T[r0][3] == []]
    r.line("tasks that need no sample: " + ", ".join(x for x in fr if x != "sample"))
    r.kv("volume asked by the tests", sum(v[2] for v in T.values()), ".2f", "mL")
    order = m.best_single_operator(T)
    r.kv("best of all orders", order[0], ".0f", "min")
    worst = 0
    import itertools
    ops = [n for n, v in T.items() if v[0] == "op" and n != "sample"]
    for perm in itertools.permutations(ops):
        end, free = {}, 0.0
        for n in ["sample"] + list(perm):
            end[n] = free + T[n][1]
            free = end[n]
        pend = [n for n in T if n not in end]
        while pend:
            for n in list(pend):
                if all(q in end for q in T[n][3]):
                    end[n] = max(end[q] for q in T[n][3]) + T[n][1]
                    pend.remove(n)
        worst = max(worst, max(end.values()))
    r.kv("worst of all orders", worst, ".0f", "min")
    r.kv("worst against best, activity", 100 * m.wait_cost(lam, worst - order[0]), ".2f", "%")
    own = {n: ((("op",) + tuple(v[1:])) if n in ("id_read1", "id_read2") else v) for n, v in T.items()}
    r.kv("analyst also does both readings: hand work, best",
         f"{sum(v[1] for v in own.values() if v[0] == 'op'):.0f}, {best_with_release(own):.0f}", "", "min")
    r.kv("ratio over 12 and over 10 min, F-18", f"{m.surv(12, lam):.3f}, {m.surv(10, lam):.3f}")
    r.kv("ratio over 12 min, C-11, Ga-68", f"{m.surv(12, c.lam('C-11')):.3f}, {m.surv(12, c.lam('Ga-68')):.3f}")
    for tt in (10, 12):
        r.kv(f"half-life error, {tt} min, 0.5 % per reading", 100 * math.sqrt(2) * 0.005 / (lam * tt), ".1f", "%")
    r.save(c.out("l_qcflow"))
    c.publish(qc_cp=cp, qc_makespan_1op=m1, qc_makespan_2op=m2, qc_worst=worst)
    return s1, T


def best_with_release(T):
    """Shortest time for one operator over every order, when an operator task may have to wait."""
    import itertools
    ops = [n for n, v in T.items() if v[0] == "op" and n != "sample"]
    best = 1e9
    for perm in itertools.permutations(ops):
        if perm.index("id_read1") > perm.index("id_read2"):
            continue
        end, free = {"sample": T["sample"][1]}, T["sample"][1]
        for n in perm:
            if n == "id_read2":
                free = max(free, end["id_read1"] + T["id_wait"][1])
            free += T[n][1]
            end[n] = free
        best = min(best, max([free, end["endo_prep"] + T["endo_read"][1], end["rcp_prep"] + T["rcp_run"][1], end["gc_prep"] + T["gc_run"][1]]))
    return best


def counter():
    r = head("Waiting for the counter")
    Q = c.QCC
    A = c.batch_activity(c.T_DISP)
    a0 = A * 1e6 * Q["sample_mL"] / c.BL["vial_mL"]
    t = m.wait_for_activity(a0, Q["a_max_Bq"], lam)
    r.kv("batch at the end of dispensing", A / 1000, ".2f", "GBq")
    r.kv("sample", a0 / 1e6, ".1f", "MBq")
    r.kv("factor above the counter limit", a0 / Q["a_max_Bq"], ".0f")
    r.kv("wait", f"{t:.0f} min, {t / 60:.1f} h")
    r.kv("dilution 1000 times", a0 / 1000 / 1e6, ".3f", "MBq")
    r.kv("counts in 60 s of the diluted sample", m.counts_decaying(Q["eps"], a0 / 1000, lam / 60, Q["count_s"]), ".3e")
    li = m.LN2 / (Q["T_half_imp_d"] * 1440)
    for h in (0, 6, 12, t / 60, 24):
        r.line(f"  {h:5.1f} h: F-18 left {m.surv(60 * h, lam):.3e}; impurity ratio {m.impurity_ratio(Q['rho0_impurity'], lam, li, 60 * h):.3e}")
    r.kv("ratio reaches one after", -math.log(Q["rho0_impurity"]) / (lam - li) / 60, ".1f", "h")
    r.kv("impurity counts in 60 s at that ratio 1e-5", Q["eps"] * a0 * 1e-5 * 60, ".3e")
    r.save(c.out("l_counter"))
    c.publish(counter_wait=t)


def release():
    r = head("Wait or release")
    R = c.REL
    w, s, L = m.wait_cost(lam, R["tau_min"]), R["s_detect"], R["loss_ratio"]
    r.kv("cost of 15 min", w, ".4f")
    r.kv("break-even p", m.breakeven_p(lam, 15, s, L), ".5f")
    r.table(["p", "release", "wait"], [[p, p * L, w + (1 - s) * p * L] for p in R["p_bad"]], [".4f", ".3f", ".3f"])
    for LL in (10, 30, 100, 300, 1000):
        r.kv(f"L = {LL}: break-even", 1000 * m.breakeven_p(lam, 15, s, LL), ".3f", "per 1000")
    f = c.STE["sample_mL"] / c.STE["batch_mL"]
    r.kv("sterility test, 14 days, one unit: break-even", 1 / (f * L), ".3f")
    for a in c.SIZ["false_reject"]:
        r.kv(f"break-even if {100 * a:.0f} % of good batches are rejected", 1000 * m.breakeven_false_reject(lam, 15, s, L, a), ".3f", "per 1000")
    r.kv("same test in one minute", m.breakeven_p(lam, 1, f, L), ".5f")
    r.kv("our p, 14 steps", m.p_any(14, .002), ".4f")
    r.kv("5 min late answer: cost", m.wait_cost(lam, 20), ".4f")
    r.save(c.out("l_release"))


def portions():
    r = head("Portions from one decaying vial")
    D = c.DSP
    v = m.withdrawal_volumes(D["vial_MBq_at_cal"], D["vial_mL"], D["dose_MBq"], lam, D["slot_min"], D["n_slots"], D["handling_min"])
    s = 0
    for i, x in enumerate(v):
        s += x
        r.line(f"  {i + 1} at {20 * i:3d} min: {D['vial_MBq_at_cal'] / 10 * m.surv(20 * i, lam):6.1f} MBq/mL, draw {x:.3f} mL, sum {s:.3f}")
    r.kv("last over first", v[-1] / v[0], ".3f")
    r.kv("activity share taken by a constant volume, last", v[0] / v[-1], ".3f")
    k = D["n_slots"]
    while s + D["dose_MBq"] * math.exp(lam * (10 + 20 * k)) / 500 <= D["vial_mL"] - D["qc_sample_mL"]:
        s += D["dose_MBq"] * math.exp(lam * (10 + 20 * k)) / 500
        k += 1
    r.kv("portions until 9 mL are used", k, "d")
    r.kv("if all were drawn at once", 9 * 500 / (200 * math.exp(lam * 10)), ".1f")
    p = c.INT["p_per_intervention"]
    r.kv("8 punctures: chance of at least one unit", m.p_any(8, p), ".4f")
    r.save(c.out("l_portions"))


def air():
    r = head("Air monitoring as counting")
    M = c.MON
    V = M["flow_L_min"] * M["run_min"] / 1000
    r.kv("sampled volume", V, ".2f", "m3")
    for x in M["c_levels_per_m3"]:
        r.line(f"  {x:5.1f} per m3: zero with chance {math.exp(-x * V):.4f}")
    r.kv("volume for 95 % at one per m3", m.volume_for_detection(1, .95), ".3f", "m3")
    r.kv("time at 100 L/min", m.volume_for_detection(1, .95) / .1, ".0f", "min")
    k = M["v_dep_m_s"] * M["plate_area_m2"] * M["plate_h"] * 3600
    r.kv("plate: air volume it stands for", k, ".3f", "m3")
    mu = M["mean_per_sample"]
    r.kv("mean 0.2: chance of 1 or more, 2 or more", f"{-math.expm1(-mu):.3f}, {m.p_at_least_two(mu):.4f}")
    r.kv("30 samples: some sample has 2 or more", 1 - (1 - m.p_at_least_two(mu)) ** 30, ".3f")
    r.save(c.out("l_air"))


def rooms():
    r = head("Rooms, roles and air")
    R = c.ROOMS
    tot, by = 0.0, {}
    for n, ro, a in zip(R["names"], R["role"], R["area_m2"]):
        q = m.supply_flow_m3_s(a, R["height_m"], R["ach_by_role"][ro])
        tot += q
        x = by.setdefault(ro, [0, 0.0, 0.0])
        x[0] += 1; x[1] += a; x[2] += q
    A = sum(R["area_m2"])
    r.kv("area, flow", f"{A:.0f} m2, {tot:.4f} m3/s")
    for ro, (k, a, q) in by.items():
        r.line(f"  role {ro}: {k} rooms, {a:.0f} m2 ({100 * a / A:.0f} %), {q:.3f} m3/s ({100 * q / tot:.0f} %)")
    P = c.PEO
    g = m.gown_minutes(P["gown_stages"], P["gown_min_per_stage"], P["degown_min"])
    r.kv("gowning per entry, per shift", f"{g:.0f}, {g * P['entries_per_shift']:.0f}", "", "min")
    r.save(c.out("l_rooms"))
    c.publish(rooms_Q_total=tot)


def lab():
    r = head("Counting room beside a store")
    L = c.LBG
    k0 = m.kerma_rate(c.GAMMA_F18, L["A_store_MBq"], L["d_m"])
    k = k0 * L["T_wall"]
    r.kv("without wall, behind wall", f"{k0:.1f}, {k:.3f}", "", "uGy/h")
    r.kv("over natural background", k / L["K_bg_uGy_h"], ".1f")
    lim = L["frac_allowed"] * L["K_bg_uGy_h"]
    r.kv("factor to a tenth of background", k / lim, ".0f")
    r.kv("more lead for that", 10 * math.log(k / lim) / c.MU_PB, ".1f", "mm")
    r.kv("distance alone for that", L["d_m"] * math.sqrt(k / lim), ".0f", "m")
    r.kv("time alone for that", math.log(k / lim) / lam / 60, ".1f", "h")
    r.save(c.out("l_lab"))


def frame():
    r = head("Requirements against tests; clocks")
    F = c.FRM
    cov, orph = m.coverage(F["trace"])
    r.kv("requirements with a test", f"{len(cov)} of {F['req_n']}")
    r.kv("without", str([i + 1 for i in range(F["req_n"]) if i not in cov]))
    r.kv("tests with no requirement", str([j + 1 for j in orph]))
    r.kv("changed 3 and 8 touch tests", str([j + 1 for j in m.impact(F["trace"], F["changed"])]))
    for s in c.REC["clock_err_s"]:
        r.kv(f"clock error {s:.0f} s", 100 * math.expm1(lam * s / 60), ".3f", "%")
    r.save(c.out("l_frame"))


def surface():
    r = head("A surface that is cleaned at intervals")
    C = c.CLN
    for L in C["logs_per_clean"]:
        r.kv(f"{L:.0f} logs: before a clean", m.level_before_clean(C["deposit_per_m2_h"], C["interval_h"], L), ".2f", "/m2")
    r.kv("no build-up level g T", C["deposit_per_m2_h"] * C["interval_h"], ".0f", "/m2")
    r.save(c.out("l_surface"))


if __name__ == "__main__":
    for f in (line, people, steps, costs, iso, filt, sample, zero, qcflow, counter, release, portions, air, rooms, lab, frame, surface):
        f()
        print()
