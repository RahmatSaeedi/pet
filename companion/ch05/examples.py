"""Chapter 5 worked examples (v5): new cases for the methods of the lessons.

Every number printed in examples 5-1 to 5-10 that no older program of the
chapter makes comes from here. Case data that are not in the register are the
exercise data of the example itself (the reader sees them in the question).
"""
from __future__ import annotations

import math

import numpy as np

from common import data, load, model
from homayoun.report import Report
import ga68_routes
import we3_mcda
import we5_lcod
import we13_backup


# [start: hospital_c]
def hospital_c(patients_week: int = 3):
    """5-1: generator Ga-68 to hospital C by road, the half-life that would
    reach it at cap 5, and a generator of its own: all patients of a week on
    one day, with Chapter 4's best elution schedule for the ageing 3.70 GBq
    generator. From the start of the wash to release: Chapter 4's chain
    (40 min); the 60 min of route.process_to_dispatch_min is for Ga-68 made on
    the cyclotron, whose target work comes first."""
    road = data.reg("hospitals.h_c")[1]
    proc = sum(data.reg("ga68.elution_to_release_min"))
    wait = data.reg("route.wait_before_injection_min")
    t = proc + road + wait
    f = 2.0 ** (t / data.half_life("Ga-68", "min"))
    need_half = t / math.log2(5.0)
    f_home = 2.0 ** ((proc + wait) / data.half_life("Ga-68", "min"))
    life = load(4, "we4_life")
    a_cal = data.reg("gen_ge68.a_cal_large_GBq") * 1000          # MBq
    price = data.reg("econ04.price_generator_large_EUR")
    per_batch = data.reg("econ04.cost_per_batch_EUR")
    plan = []                             # (served, elutions) of each week
    for w in range(life.shelf_weeks()):
        a1 = life.model.column_at_day_start(a_cal, life.L1, (7 * w + 3) * life.DAY)
        plan.append(life._best(a1, patients_week))
    work = life.working_weeks() / life.shelf_weeks()     # 75 of 78, Chapter 4
    n, nb = (work * sum(x[k] for x in plan) for k in (0, 1))
    weeks_with = [sum(1 for x in plan if x[1] == k) for k in (1, 2, 3)]
    return (t, f, need_half, f_home, n, nb, weeks_with,
            (price + nb * per_batch) / n)
# [end: hospital_c]


# [start: two_roads]
def two_roads(p_s: float = 0.95, p_r: float = 0.98, days: float = 250.0,
              patients: float = 6.0):
    """5-2: hospital B with one or two suppliers on one or two roads."""
    chain = 1 - p_s * p_r
    cases = {
        "one supplier, its road": chain,
        "two suppliers, two roads": chain ** 2,
        "two suppliers, one pass": 1 - p_r * (1 - (1 - p_s) ** 2),
        "three suppliers, one pass": 1 - p_r * (1 - (1 - p_s) ** 3),
    }
    return {k: (u, days * u, days * u * patients) for k, u in cases.items()}


def two_roads_by_listing(p_s: float = 0.95, p_r: float = 0.98) -> float:
    """The same shared pass, by listing the eight states of road and suppliers."""
    u = 0.0
    for road in (0, 1):
        for a in (0, 1):
            for b in (0, 1):
                pr = ((p_r if road else 1 - p_r) * (p_s if a else 1 - p_s)
                      * (p_s if b else 1 - p_s))
                if not (road and (a or b)):
                    u += pr
    return u
# [end: two_roads]


# [start: three_offers]
def three_offers():
    """5-3: three Lu-177 offers. Screen: no carrier added. Two remain."""
    weeks, price, flex = np.array([2.0, 0.5]), np.array([5200.0, 6000.0]), np.array([8.0, 4.0])
    s = np.column_stack([10 * (weeks - 4) / (0 - 4), 10 * (price - 8000) / (4000 - 8000), flex])
    w = np.array([0.4, 0.4, 0.2])
    flip = model.crossover_analytic(s, w, 0, 0, 1)
    doses = we5_lcod.solve()[3]
    per_week = doses / 52
    implied = (w[0] / w[1]) * 400 * doses / (0.4 * per_week)
    asked = (price[1] - price[0]) * doses / ((weeks[0] - weeks[1]) * per_week)
    return s, w, s @ w, flip, doses, per_week, implied, asked
# [end: three_offers]


# [start: mass_expiry]
def mass_expiry(a0_gbq: float = 10.0, m0_ug: float = 10.0, a_inj_gbq: float = 0.25):
    """5-4: when does the ligand mass of one injection reach its limit?"""
    # receptor illustration (A-099): K_D 1 nM, 15 L, occupancy 0.1, 1000 g/mol
    lim = model.mass_limit_ug(1e-9, 15.0, 0.1, 1000.0)
    m_first = a_inj_gbq / a0_gbq * m0_ug
    th = data.half_life("F-18", "min")
    t = th * math.log2(lim / m_first)
    t_half = th * math.log2(lim / (m_first / 2))
    frac = a_inj_gbq / (a0_gbq * 2 ** (-t / th))
    return lim, m_first, lim / m_first, t, frac, t_half
# [end: mass_expiry]


# [start: cheap_loan]
def cheap_loan(r: float = 0.04, scans: int = 500):
    """5-5: the same two options with a 4 % loan and with a free one; price of
    one C-11 scan; and the extra cost with the doses of all three hospitals."""
    out = {}
    d = round(we5_lcod.solve()[0])          # the example gives the reader whole doses
    wide = d + sum(data.reg(f"hospitals.h_{k}")[2] for k in "abc") * data.reg("campus.work_days")
    capex, life = data.reg("costs.capex_M"), data.reg("costs.lifetime_a")
    fixed, var = data.reg("costs.fixed_opex_M"), data.reg("costs.variable_per_dose")
    for rate in (0.0, r, data.reg("costs.discount_rate")):
        fy = {k: capex[k] * model.crf(rate, life[k]) + fixed[k] for k in "AB"}
        c = {k: fy[k] * 1e6 / d + var[k] for k in "AB"}
        dstar = (fy["B"] - fy["A"]) * 1e6 / (var["A"] - var["B"])
        extra = (c["B"] - c["A"]) * d / 1e6
        out[rate] = (model.crf(rate, life["A"]), model.crf(rate, life["B"]), fy, c,
                     dstar, extra, extra * 1e6 / scans,
                     fy["B"] - fy["A"] - (var["A"] - var["B"]) * wide / 1e6)
    return d, wide, out
# [end: cheap_loan]


# [start: noise_or_bias]
def noise_or_bias(hw: float, shift_c: float = 0.0, kappa: float = 50.0,
                  n: int = 20000, seed: int = 1):
    """5-8: judged scores with random noise +/- hw, or option C moved up by
    shift_c in every judged criterion. Share of sets with B above C."""
    s, w0, *_ = we3_mcda.solve()
    s = s.copy()
    s[2, 2:] = np.minimum(s[2, 2:] + shift_c, 10.0)
    rng = np.random.default_rng(seed)
    w = rng.dirichlet(np.asarray(w0) * kappa, n)
    noise = rng.uniform(-hw, hw, (n,) + s.shape) if hw > 0 else np.zeros((n,) + s.shape)
    noise[:, :, :2] = 0.0
    tot = np.einsum("noc,nc->no", np.clip(s[None] + noise, 0, 10), w)
    share = float(np.mean(tot[:, 1] > tot[:, 2]))
    return share, math.sqrt(share * (1 - share) / n), s @ np.asarray(w0)
# [end: noise_or_bias]


# [start: hospitals_down_day]
def hospitals_down_day(a_door: float = 17.42, door_min: float = 690.0):
    """5-9: the hospitals' shipment, bought from the backup supplier."""
    road = data.reg("imaging_agents.backup_transport_min")
    chain = data.reg("route.process_to_dispatch_min")["F-18"]
    th = data.half_life("F-18", "min")
    disp = a_door * 2 ** (road / th)
    eob = we13_backup.eob_equivalent(disp)
    t_disp = door_min - road
    return disp, eob, t_disp, t_disp - chain, t_disp - chain - 60.0
# [end: hospitals_down_day]


def reactor_break_even():
    """5-6: reactor availability at which reactor + one supplier equals two
    like suppliers with the beta model (weekly)."""
    p = 0.97                                   # weekly Lu-177 supplier, we8_lu177
    b = data.reg("reliability.common_cause_beta")
    u = 1 - p
    two = ((1 - b) * u) ** 2 + b * u
    return u, two, 1 - two / u


def loan_table(r: float, years: int, c0: float):
    c, debt, rows = c0 * model.crf(r, years), c0, []
    for y in range(1, years + 1):
        i = debt * r
        rows.append((y, debt, i, c, debt + i - c))
        debt = debt + i - c
    return rows


def pairs():
    """Lesson e-ahp: the 3 x 3 matrix of the three answers 2, 3, 4."""
    j = np.array([[1, 2, 4], [1 / 2, 1, 3], [1 / 4, 1 / 3, 1]])
    steps = model.power_iteration(j, 6)
    mu = steps[-1][1]
    ci = (mu - 3) / 2
    return steps, mu, ci, ci / 0.58


def clock(m: float) -> str:
    return f"{int(m) // 60}:{int(round(m)) % 60:02d}"


def main():
    r = Report()
    t, f, hl, fh, n, nb, wk, c = hospital_c()
    r.line("5-1 Ga-68 for hospital C")
    r.kv("minutes EOB/elution to injection", t, ".0f")
    r.kv("F by road", f, ".2f")
    r.kv("half-life needed at cap 5", hl, ".1f", "min")
    r.kv("F with its own generator (no road)", fh, ".2f")
    r.kv("doses; batches in its working weeks", f"{n:.0f}; {nb:.1f}")
    r.kv("weeks with 1, 2, 3 elutions", f"{wk[0]}, {wk[1]}, {wk[2]}")
    r.kv("cost per dose", c, ".0f")
    r.line()
    r.line("5-2 Hospital B: road 0.98, supplier 0.95")
    r.table(["case", "hole", "days/a", "patients/a"],
            [[k, *v] for k, v in two_roads().items()], ["s", ".5f", ".2f", ".0f"])
    r.kv("shared pass, by listing eight states", two_roads_by_listing(), ".5f")
    r.line()
    s, w, tot, flip, doses, pw, imp, ask = three_offers()
    r.line("5-3 Lu-177 offers 2 and 3 (offer 1 is screened out)")
    r.table(["offer", "reliability", "price", "flexibility", "total"],
            [[str(k + 2), *s[k], tot[k]] for k in range(2)], ["s", ".2f", ".2f", ".2f", ".2f"])
    r.kv("flip weight of reliability", flip, ".3f")
    r.kv("doses a year / a week", f"{doses:.0f} / {pw:.2f}")
    r.kv("money per lost dose in the weights", imp, ".0f")
    r.kv("money per dose saved by offer 3", ask, ".0f")
    r.line()
    lim, m1, k, t4, frac, t5 = mass_expiry()
    r.line("5-4 A vial that expires by mass")
    r.kv("mass limit", lim, ".3f", "ug")
    r.kv("mass of one injection at EOS", m1, ".3f", "ug")
    r.kv("factor; time to the limit", f"{k:.2f}; {t4:.0f} min")
    r.kv("share of the vial in one syringe then", frac, ".3f")
    r.kv("with half the ligand: time", t5, ".0f", "min")
    r.line()
    d, wide, out = cheap_loan()
    r.line(f"5-5 LCOD with three rates; {d:.0f} doses a year")
    r.table(["rate", "CRF 15", "CRF 20", "F_A M", "F_B M", "c_A", "c_B"],
            [[f"{x:.2f}", v[0], v[1], v[2]["A"], v[2]["B"], v[3]["A"], v[3]["B"]]
             for x, v in out.items()], ["s", ".5f", ".5f", ".4f", ".4f", ".0f", ".0f"])
    r.table(["rate", "break-even", "extra M", "per C-11 scan", f"extra M at {wide:.0f}"],
            [[f"{x:.2f}", *v[4:]] for x, v in out.items()],
            ["s", ".0f", ".2f", ".0f", ".2f"])
    r.line()
    u, two, pr = reactor_break_even()
    r.line("5-6 Weekly Lu-177")
    r.kv("two suppliers: hole", two, ".6f")
    r.kv("reactor availability that ties", pr, ".3f")
    r.line()
    r.line("5-8 Share of 20000 committees with B above C (standard error)")
    for name, hw, sh in (("weights only", 0.0, 0.0), ("judged scores +/- 1", 1.0, 0.0),
                         ("judged scores +/- 2", 2.0, 0.0), ("C one point too high", 0.0, 1.0)):
        p, se, tt = noise_or_bias(hw, sh)
        r.kv(name, f"{p:.3f} ({se:.3f}); totals {tt[1]:.2f} {tt[2]:.2f}")
    r.line()
    disp, eob, td, teob, tcall = hospitals_down_day()
    r.line("5-9 Hospitals on the down day")
    r.kv("dispatch at the supplier", f"{disp:.1f} GBq at {clock(td)}")
    r.kv("supplier EOB", f"{eob:.1f} GBq at {clock(teob)}")
    r.kv("latest call, made on request", clock(tcall))
    r.line()
    r.line("Loan of 14 M at 8 % over 20 years (lesson f-money)")
    rows = loan_table(0.08, 20, 14.0)
    r.table(["year", "debt", "interest", "payment", "left"],
            [list(x) for x in rows if x[0] in (1, 2, 3, 19, 20)], ["d", ".2f", ".2f", ".2f", ".2f"])
    r.line()
    steps, mu, ci, cr = pairs()
    r.line("Three answers 2, 3, 4 (lesson e-ahp): power iteration")
    r.table(["step", "w1", "w2", "w3", "mu"],
            [[k + 1, *x, m] for k, (x, m) in enumerate(steps)], ["d", ".3f", ".3f", ".3f", ".2f"])
    r.kv("CR", cr, ".3f")
    g = ga68_routes.solve()
    r.kv("Ga-68 programme of lesson g-routes runs", "yes" if g else "no")
    r.save("companion/ch05/expected/examples.txt")


if __name__ == "__main__":
    main()
