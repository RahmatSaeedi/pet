"""Chapter 1 lesson checks: the hand calculations of the theory lessons,
repeated by program, and the plot data of the teaching figures.

Outputs (companion/ch01/expected/):
  lesson_photon.txt      annihilation photon energy from m_e c^2 (sec-ch01-b-tracer)
  lesson_decay.txt       decay constant, decay factor, atoms and mass of a dose
  lesson_t10.txt         time to a fraction p left, t10 (sec-ch01-d-class)
  lesson_growth.txt      deterministic logistic demand path (sec-ch01-h-growth)
  lesson_triangular.txt  triangular distribution by hand (sec-ch01-h-uncertainty)
  lesson_little.txt      Little's law for uptake rooms (sec-ch01-i-little)
CSVs: diagrams/data/ch01-decay.csv, ch01-logistic.csv, ch01-triangular.csv.
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.report import Report, write_csv


# [start: decay]
def decay_numbers(a_bq: float, t_half_min: float, mass_u: float):
    """lambda (1/min, 1/s), factor after 1 and 60 min, atoms and mass (g)
    of a sample of activity a_bq."""
    lam_min = math.log(2.0) / t_half_min
    lam_s = lam_min / 60.0
    atoms = a_bq / lam_s                     # A = lambda N -> N = A / lambda
    grams = atoms * mass_u / data.constant("NA_per_mol")
    f1, f60 = math.exp(-lam_min), math.exp(-60 * lam_min)
    return lam_min, lam_s, f1, f60, atoms, grams
# [end: decay]


def photon():
    me = data.constant("me_kg")
    c = data.constant("c_m_per_s")
    e = data.constant("e_C")
    joule = me * c ** 2
    r = Report()
    r.line("Annihilation photon energy E = m_e c^2")
    r.kv("m_e c^2", joule, ".4e", "J")
    r.kv("m_e c^2 / e", joule / e / 1e3, ".2f", "keV")
    r.kv("CODATA m_e c^2", data.constant("me_c2_MeV") * 1e3, ".3f", "keV")
    r.save("companion/ch01/expected/lesson_photon.txt")


def decay():
    m_u = 18 + data.mass_excess("F-18") / data.constant("u_c2_MeV")   # MeV / MeV
    lm, ls, f1, f60, n, g = decay_numbers(250e6, TH, m_u)
    r = Report()
    r.line(f"F-18: T1/2 = {TH} min; one dose of 250 MBq")
    r.kv("lambda", lm, ".6f", "1/min")
    r.kv("lambda", ls, ".4e", "1/s")
    r.kv("mean life 1/lambda", 1 / lm, ".1f", "min")
    r.kv("left after 1 min", f1, ".5f")
    r.kv("lost per minute", 100 * (1 - f1), ".3f", "%")
    r.kv("left after 60 min", f60, ".4f")
    r.kv("atomic mass of F-18", m_u, ".6f", "u")
    r.kv("atoms in 250 MBq", n, ".4e")
    r.kv("mass of F-18 in 250 MBq", g * 1e12, ".1f", "pg")
    r.save("companion/ch01/expected/lesson_decay.txt")
    rows = []
    for t in np.linspace(0, 360, 145):
        rows.append([t] + [math.exp(-math.log(2) / data.half_life(x, "min") * t)
                           for x in ("C-11", "Ga-68", "F-18")])
    write_csv("diagrams/data/ch01-decay.csv", ["t", "c11", "ga68", "f18"], rows)


MENU = [("F-18", 60, "min", "FDG"), ("F-18", 80, "min", "tau/FES"),
        ("Ga-68", 60, "min", "PSMA/SSTR"), ("Cu-64", 1, "h", "SSTR"),
        ("Zr-89", 72, "h", "antibody"), ("Rb-82", 1.5, "min", "perfusion"),
        ("C-11", 20, "min", "-")]


def menu():
    """Positrons per second at the start of imaging per MBq injected:
    R = 1e6 b exp(-lambda t_u) (eq-ch01-positron-rate)."""
    r = Report()
    r.line("Positron rate at the start of imaging per MBq injected")
    r.line("R = 1e6 * b * exp(-lambda t_u)  (positrons per second)")
    r.line()
    tab = []
    for name, tu, unit, use in MENU:
        f = math.exp(-math.log(2) * tu / data.half_life(name, unit))
        b = data.nuclear()["nuclides"][name]["beta_plus"]["intensity"] / 100
        tab.append([name, use, f"{tu:g} {unit}", f, b, 1e6 * b * f])
    r.table(["nuclide", "use", "t_u", "exp(-lam t_u)", "b", "R 1/s"], tab,
            ["s", "s", "s", ".4f", ".4f", ".3e"])
    r.save("companion/ch01/expected/lesson_menu.txt")


def chain_onsite():
    """One 250 MBq injection in the campus centre (sec-ch01-e-chain) and the
    relative sensitivities of A_EOB (sec-ch01-e-sens)."""
    from homayoun.decay import Stage, chain_factor, back_calculate
    st = inputs.stages_eob_to_release()
    st += [Stage("on-site transfer", data.reg("fdg.onsite_transfer_min")),
           Stage("syringe residual", 0.0, data.reg("fdg.syringe_eff"))]
    a_inj = data.reg("fdg.admin_activity_MBq")
    lam = math.log(2) / TH
    t_tot = sum(x.duration for x in st)
    eta = math.prod(x.yield_ for x in st)
    r = Report()
    r.line(f"One injection of {a_inj:.0f} MBq in the campus PET centre")
    r.line()
    r.table(["stage", "t_i min", "eta_i"],
            [[x.name, x.duration, x.yield_] for x in st], ["s", ".0f", ".4f"])
    r.line()
    r.kv("total time T", t_tot, ".0f", "min")
    r.kv("lambda T", lam * t_tot, ".4f")
    r.kv("exp(-lambda T)", math.exp(-lam * t_tot), ".4f")
    r.kv("product of yields", eta, ".4f")
    r.kv("chain factor Phi", chain_factor(st, TH), ".4f")
    r.kv("required A_EOB", back_calculate(a_inj, st, TH), ".0f", "MBq")
    r.save("companion/ch01/expected/lesson_chain.txt")
    r = Report()
    r.line("Relative sensitivity of A_EOB")
    r.kv("d lnA / dt (any stage)", 100 * lam, ".4f", "% per min")
    r.kv("+10 min, exact", 100 * (math.exp(10 * lam) - 1), ".2f", "%")
    y = data.reg("fdg.synthesis_yield_ndc")
    r.kv("d lnA / d eta at eta = 0.60", -1 / y, ".3f")
    r.kv("yield 0.60 -> 0.63, exact", 100 * (y / (y + 0.03) - 1), ".2f", "%")
    r.kv("minutes worth 1 point of yield", model.equivalent_minutes(y, TH), ".2f",
         "min")
    r.save("companion/ch01/expected/lesson_sens.txt")


def batch_small():
    """Hand-calculation cases of the batch and overfill lessons."""
    a = data.reg("fdg.admin_activity_MBq") / 1000.0
    eta_post = data.reg("fdg.qc_eff") * data.reg("fdg.syringe_eff")
    lam = math.log(2) / TH
    times = model.schedule(45.0, 4, 30.0)              # minutes after EOS
    r = Report()
    r.line("Four patients every 30 min, first 45 min after EOS, 250 MBq each")
    r.kv("eta_post = QC x syringe", eta_post, ".4f")
    r.kv("terms exp(lambda (t_k - t_1))",
         " ".join(f"{math.exp(lam * (t - times[0])):.4f}" for t in times))
    r.kv("q = exp(lambda Delta)", math.exp(lam * 30), ".4f")
    r.kv("geometric sum (q^n - 1)/(q - 1)",
         (math.exp(lam * 120) - 1) / (math.exp(lam * 30) - 1), ".4f")
    r.kv("A_EOS, direct sum", model.batch_need(times, a, 0.0, TH, eta_post), ".4f", "GBq")
    r.kv("A_EOS, closed form", model.batch_need_geometric(4, 45.0, 30.0, a, 0.0, TH,
                                                          eta_post), ".4f", "GBq")
    r.save("companion/ch01/expected/lesson_batch.txt")
    r = Report()
    km, t_tr, n = data.reg("hospitals.h_c")
    first = data.reg("hospitals.first_injection_after_arrival_min")
    step = data.reg("hospitals.injection_interval_min")
    need = model.batch_need(model.schedule(first, n, step), a, 0.0, TH,
                            data.reg("fdg.syringe_eff"))
    r.line(f"Hospital C: {n} patients, transport {t_tr:.0f} min")
    r.kv("need at arrival", need, ".3f", "GBq")
    r.kv("overfill factor G = exp(lambda t_tr)", model.overfill_factor(t_tr, TH), ".4f")
    r.kv("allocation at dispatch", need * model.overfill_factor(t_tr, TH), ".3f", "GBq")
    for f in (2.0, 3.0):
        r.kv(f"longest transport for G_max = {f:g}", TH * math.log2(f), ".1f", "min")
    r.line()
    # all three hospitals and a 20 min traffic delay on every route
    eta_syr = data.reg("fdg.syringe_eff")
    needs, trans, names = [], [], []
    for key, label in (("h_a", "A"), ("h_b", "B"), ("h_c", "C")):
        _, t, k = data.reg(f"hospitals.{key}")
        needs.append(model.batch_need(model.schedule(first, k, step), a, 0.0, TH,
                                      eta_syr))
        trans.append(t)
        names.append(label)
    alloc, total, s_act, s_need = model.dispatch_split(needs, trans, TH)
    late, total_late, _, _ = model.dispatch_split(needs, [t + 20 for t in trans], TH)
    r.line("Three hospitals: need at arrival and allocation at dispatch (GBq)")
    r.table(["hospital", "t_tr min", "need", "G", "alloc", "alloc +20 min"],
            [[nm, t, nd, model.overfill_factor(t, TH), al, al2]
             for nm, t, nd, al, al2 in zip(names, trans, needs, alloc, late)],
            ["s", ".0f", ".3f", ".4f", ".3f", ".3f"])
    r.kv("total at dispatch", total, ".2f", "GBq")
    r.kv("total with 20 min delay", total_late, ".2f", "GBq")
    r.kv("increase from the delay", 100 * (total_late / total - 1), ".1f", "%")
    r.save("companion/ch01/expected/lesson_overfill.txt")
    write_csv("diagrams/data/ch01-overfill.csv",
              ["idx", "need", "alloc", "late"],
              [[i + 1, nd, al, al2] for i, (nd, al, al2) in
               enumerate(zip(needs, alloc, late))])


def t10():
    r = Report()
    r.line("Time until a fraction p of the activity is left: t_p = T log2(1/p)")
    r.kv("log2(10)", math.log2(10), ".4f")
    tab = []
    for x in ("C-11", "Ga-68", "F-18"):
        t = data.half_life(x, "min")
        tab.append([x, t, t * math.log2(2), t * math.log2(4), t * math.log2(10)])
    r.table(["nuclide", "T1/2 min", "p=1/2", "p=1/4", "p=1/10"], tab,
            ["s", ".3f", ".1f", ".1f", ".1f"])
    r.line()
    r.line("Reactor products and generator daughters (sec-ch01-d-class)")
    tab = []
    for x in ("Tc-99m", "Mo-99", "I-131", "Lu-177"):
        h = data.half_life(x, "h")
        tab.append([x, h, h * math.log2(10), h * math.log2(10) / 24])
    r.table(["nuclide", "T1/2 h", "t10 h", "t10 d"], tab, ["s", ".2f", ".1f", ".1f"])
    r.kv("Lu-177 left after 10 h", 100 * 2 ** (-10 / data.half_life("Lu-177", "h")), ".1f", "%")
    r.kv("C-11 left after 2 h", 100 * 2 ** (-2 / data.half_life("C-11", "h")), ".1f", "%")
    r.save("companion/ch01/expected/lesson_t10.txt")


def growth():
    P = data.reg("campus.catchment_population")
    need0 = sum(v for _, v in model.epi_scans(P, inputs.indications()))
    g = data.reg("campus.population_growth")
    s0 = data.reg("epi.start_fraction")
    rr = data.reg("epi.adoption_rate")
    per_day = model.capacity_per_day(1, data.reg("pet.day_hours"),
                                     data.reg("pet.availability"),
                                     data.reg("pet.slot_min"))
    wd = data.reg("campus.work_days")
    r = Report()
    r.line("Central demand path N(t) = N_need (1+g)^t / (1 + (1/s0 - 1) e^(-r t))")
    r.line(f"N_need = {need0:.0f}; g = {g}; s0 = {s0}; r = {rr} 1/a; "
           f"t = year - 1")
    r.line()
    tab = []
    for t in range(10):
        frac = 1 / (1 + (1 / s0 - 1) * math.exp(-rr * t))
        tab.append([t + 1, (1 + g) ** t, frac, need0 * (1 + g) ** t * frac])
    r.table(["year", "(1+g)^t", "adoption", "N scans/a"], tab, ["d", ".4f", ".4f", ".0f"])
    r.line()
    r.kv("inflection time ln(1/s0 - 1)/r", math.log(1 / s0 - 1) / rr, ".3f", "a")
    r.line()
    r.line("All six uncertain inputs of WE 1-5 at their low or at their high end")
    keys = ["mc_incidence_mult", "mc_fraction_mult", "mc_scans_mult",
            "mc_population_growth", "mc_start_fraction", "mc_adoption_rate"]
    tri = [data.reg(f"epi.{k}") for k in keys]

    def corner(side, t):
        m1, m2, m3, gg, ss, ra = (x[side] for x in tri)
        return need0 * m1 * m2 * m3 * (1 + gg) ** t / (1 + (1 / ss - 1) * math.exp(-ra * t))
    tab = [[y, corner(0, y - 1), corner(2, y - 1), corner(2, y - 1) / corner(0, y - 1)]
           for y in (1, 5, 10)]
    r.table(["year", "all low", "all high", "ratio"], tab, ["d", ".0f", ".0f", ".2f"])
    r.save("companion/ch01/expected/lesson_growth.txt")
    rows = []
    for t in np.linspace(0, 9, 91):
        frac = 1 / (1 + (1 / s0 - 1) * math.exp(-rr * t))
        rows.append([t + 1, need0 * (1 + g) ** t * frac, need0 * (1 + g) ** t,
                     2 * per_day * wd, 3 * per_day * wd])
    write_csv("diagrams/data/ch01-logistic.csv", ["year", "n", "need", "cap2", "cap3"], rows)


def triangular():
    a, c, b = data.reg("epi.mc_incidence_mult")
    r = Report()
    r.line(f"Triangular (a, c, b) = ({a}, {c}, {b}): incidence multiplier")
    r.kv("peak height 2/(b-a)", 2 / (b - a), ".4f")
    r.kv("F(c) = (c-a)/(b-a)", (c - a) / (b - a), ".4f")
    r.kv("mean (a+b+c)/3", model.tri_mean(a, c, b), ".4f")
    for u in (0.3, 0.8):
        r.kv(f"sample for u = {u}", float(model.tri_sample(a, c, b, u)), ".4f")
    means = [model.tri_mean(*data.reg(f"epi.{k}")) for k in
             ("mc_incidence_mult", "mc_fraction_mult", "mc_scans_mult")]
    r.kv("means of the three multipliers",
         " / ".join(f"{m:.4f}" for m in means))
    r.kv("mean of their product", float(np.prod(means)), ".4f")
    r.save("companion/ch01/expected/lesson_triangular.txt")
    rows = []
    for x in np.linspace(a, b, 141):
        pdf = 2 * (x - a) / ((b - a) * (c - a)) if x <= c else 2 * (b - x) / ((b - a) * (b - c))
        cdf = (x - a) ** 2 / ((b - a) * (c - a)) if x <= c else 1 - (b - x) ** 2 / ((b - a) * (b - c))
        rows.append([x, pdf, cdf])
    write_csv("diagrams/data/ch01-triangular.csv", ["x", "pdf", "cdf"], rows)


def poisson_small():
    """Poisson by recursion p_k = p_(k-1) mu / k (sec-ch01-i-poisson)."""
    from scipy.stats import poisson
    r = Report()
    mu, cap = 4.0, 6
    p = [math.exp(-mu)]
    for k in range(1, cap + 1):
        p.append(p[-1] * mu / k)
    r.line(f"Poisson mu = {mu:g}, capacity C = {cap}: p_k = p_(k-1) mu / k")
    r.line("  k  " + " ".join(f"{k:7d}" for k in range(cap + 1)))
    r.line("  p_k" + " ".join(f"{x:7.4f}" for x in p))
    r.kv("P(K <= C)", sum(p), ".4f")
    r.kv("P(K > C)", 1 - sum(p), ".4f")
    r.line()
    import we5_mc
    _, n_mc = we5_mc.simulate(we5_mc.SEED1)
    mu6 = float(np.percentile(n_mc[5], 50)) / data.reg("campus.work_days")
    c6 = 18
    over = float(poisson.sf(c6, mu6))
    excess = sum((k - c6) * poisson.pmf(k, mu6) for k in range(c6 + 1, 200))
    idle = c6 - mu6 + excess                   # E[max(C-K,0)]
    r.line(f"Year 6 (P50 of WE 1-5 / 250 d): mu = {mu6:.2f}, C = {c6}")
    r.kv("P(K > C)", over, ".3f")
    r.kv("mean excess per day E[max(K-C,0)]", excess, ".2f")
    r.kv("mean idle slots per day E[max(C-K,0)]", idle, ".2f")
    r.kv("net growth of waiting list per day", excess - idle, ".2f")
    r.kv("net growth per year (250 d)", 250 * (excess - idle), ".0f")
    quiet = float(poisson.cdf(c6 - 1, mu6))
    r.kv("share of days with empty places, P(K < C)", quiet, ".3f")
    r.kv("mean empty places on such a day", idle / quiet, ".1f")
    r.kv("P(K > C) for mu = C = 18", float(poisson.sf(18, 18.0)), ".3f")
    r.kv("P(K > C) for mu = 15, C = 18", float(poisson.sf(18, 15.0)), ".3f")
    r.kv("  mean excess per day", sum((k - 18) * poisson.pmf(k, 15.0) for k in range(19, 200)), ".2f")
    r.line()

    def excess_of(m, c):
        return sum((k - c) * poisson.pmf(k, m) for k in range(c + 1, 200))
    r.line("Pooling: two separate lists (mu = C = 9 each) vs one (mu = C = 18)")
    r.kv("separate: P(K > C) per list", float(poisson.sf(9, 9.0)), ".3f")
    r.kv("separate: excess per day, both", 2 * excess_of(9.0, 9), ".2f")
    r.kv("pooled: excess per day", excess_of(18.0, 18), ".2f")
    r.save("companion/ch01/expected/lesson_poisson.txt")


def little():
    hours = data.reg("pet.day_hours")
    uptake_h = data.reg("fdg.uptake_min") / 60.0
    slot_h = data.reg("pet.slot_min") / 60.0
    r = Report()
    r.line("Little's law L = lambda W for the uptake rooms (W = 1 h)")
    r.line("busy period: one injection every slot / scanners; day: over 8 h")
    tab = []
    for n in (data.reg("pet.scanners"), data.reg("pet.scanners_expansion")):
        per_day = model.capacity_per_day(n, hours, data.reg("pet.availability"),
                                         data.reg("pet.slot_min"))
        lam_busy = n / slot_h                    # injections per hour
        lam_day = per_day / hours
        tab.append([n, per_day, lam_busy, model.little(lam_busy, uptake_h),
                    lam_day, model.little(lam_day, uptake_h)])
    r.table(["scanners", "pts/d", "lam busy", "L busy", "lam day", "L day"], tab,
            ["d", "d", ".3f", ".3f", ".3f", ".3f"])
    r.line()
    extra = sum(data.reg("pet60.room_times").values())          # Chapter 60, A-1180
    stay = data.reg("fdg.uptake_min") + extra
    r.line("The room is also used for preparation, injection and cleaning (Chapter 60)")
    r.kv("extra minutes per patient", extra, ".0f", "min")
    r.kv("stay in the room", stay, ".0f", "min")
    for n in (data.reg("pet.scanners"), data.reg("pet.scanners_expansion")):
        r.kv(f"mean rooms in use, {n} scanners", model.little(n / slot_h, stay / 60), ".2f")
    r.save("companion/ch01/expected/lesson_little.txt")


if __name__ == "__main__":
    photon()
    decay()
    menu()
    chain_onsite()
    batch_small()
    poisson_small()
    t10()
    growth()
    triangular()
    little()
