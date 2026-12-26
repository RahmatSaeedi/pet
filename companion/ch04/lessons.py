"""Numbers for the theory lessons of Chapter 4 (v4).

Every output checks a hand calculation that the lesson does first.

  lesson_atoms.txt        L1  atoms, mass and total decays in a vial
  lesson_branching.txt    L2  partial decay constants and half-lives
  lesson_levels.txt       L3  flow balance at the Tc-99 levels
  lesson_reach.txt        L4  probability of reaching Tc-99m, three estimates
  lesson_twomember.txt    L5  Mo-99/Tc-99m daughter activity (Bateman)
  lesson_tmax.txt         L6  t_max, pure parent and with a residual
  lesson_pairs.txt        L7-L9  regimes of seven pairs (+ generated table)
  lesson_ingrowth.txt     L8, L14  Ge-68/Ga-68 regrowth after an elution
  lesson_three.txt        L10 Mo-99 -> Tc-99m -> Tc-99 by the hand formula
  lesson_coeffs.txt       L11 Bateman coefficients by recursion
  lesson_matrix.txt       L12 matrix form, eigenvalues, matrix exponential
  lesson_euler.txt        L13 explicit/implicit Euler, stability
  lesson_periodic.txt     L15 periodic steady state of a column
  lesson_continuous.txt   L16 constant-flow elution of Rb-82
  lesson_eluate_ratio.txt L17 Ge-68/Ga-68 ratio growth after elution
  lesson_breakthrough.txt L17 ratio growth and dose-equivalence ratio
  lesson_impurity.txt     L18 long-lived impurities, storage by bisection
  lesson_doses.txt        L19 doses from one batch (closed form)
  lesson_life.txt         L20 activity criterion of useful life
  lesson_irradiation.txt  L21 Yb-177 -> Lu-177 during and after irradiation
  chapters/04/_04-gen-pairs.qmd   the pairs table (tbl-ch04-pairs)
  diagrams/data/ch04-*.csv        plot data
"""
from __future__ import annotations

import math
import os

import numpy as np

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv, ROOT
from homayoun.decay import daughter_activity

NA = 6.02214076e23
REGIME_FA = {"secular": "تعادل دیرپا", "transient": "تعادل گذرا", "none": "عدم تعادل"}

BRANCHED = [("Lu-177m", ["B-", "IT"]), ("Te-131m", ["B-", "IT"]),
            ("Tc-99m", ["IT", "B-"]), ("Cu-64", ["B+", "EC", "B-"]),
            ("Ga-68", ["B+", "EC"])]


def lam(name, unit):
    return inputs.lam_of(name, unit)


# ---------------------------------------------------------------- L1
# [start: atoms]
def atoms_in(activity_bq, name):
    """Atoms, mass (ng) and mean life (h) behind an activity."""
    lam_s = math.log(2) / data.half_life(name, "s")   # 1/s
    n = activity_bq / lam_s                           # N = A / lambda
    a_m = int(name.split("-")[1].rstrip("m"))         # mass number
    mass_ng = n * a_m / NA * 1e9                      # ~A_m g per mol
    return n, mass_ng, 1.0 / lam_s / 3600.0
# [end: atoms]


def lesson_atoms():
    cases = [("Tc-99m", 1e9), ("Ga-68", 1e9), ("Rb-82", 1e9), ("Mo-99", 1e9),
             ("Ge-68", 1.85e9), ("Sr-82", 3.33e9), ("Lu-177", 1e9)]
    r = Report()
    r.line("Atoms and mass behind an activity (N = A / lambda)")
    rows = []
    for name, a in cases:
        n, m_ng, tau = atoms_in(a, name)
        rows.append([name, a / 1e9, n, m_ng, tau])
    r.table(["nuclide", "A GBq", "atoms N", "mass ng", "mean life h"],
            rows, ["s", ".2f", ".4e", ".4g", ".4g"])
    r.line("(total decays still to come = N; mean life = 1/lambda)")
    n, _, tau = atoms_in(1e9, "Tc-99m")
    r.kv("Tc-99m, 1 GBq: decays in the first hour", 1e9 * 3600 *
         (1 - math.exp(-1 / tau)) * tau, ".4e")
    r.save("companion/ch04/expected/lesson_atoms.txt")


# ---------------------------------------------------------------- L2
def branching():
    rows = []
    for name, modes in BRANCHED:
        t = data.nuc(name)["half_life"]
        th, unit = float(t["value"]), t["unit"]
        lt = math.log(2) / th
        for m in modes:
            b = inputs.br(name, m)
            rows.append((name, m, b, lt * b, model.partial_half_life(th, b),
                         unit))
    return rows


def lesson_branching():
    r = Report()
    r.table(["nuclide", "mode", "b", "lambda_i", "T/b", "unit"],
            [list(x) for x in branching()],
            ["s", "s", ".6f", ".4e", ".5g", "s"])
    r.line("(lambda_i in 1/unit; T/b is the partial half-life of the mode)")
    r.save("companion/ch04/expected/lesson_branching.txt")


# ---------------------------------------------------------------- L3, L4
def lesson_levels():
    beta, _, gam, _, target = inputs.mo99_scheme()
    levels = sorted({g.frm for g in gam} | {g.to for g in gam}
                    | {lv for lv, _ in beta}, reverse=True)
    r = Report()
    r.line("Flow balance at the Tc-99 levels (per 100 Mo-99 decays):")
    r.line("in = beta feeding + transitions ending there; out = transitions")
    r.line("leaving (photons + conversion electrons, I (1 + alpha))")
    rows = []
    for lv in levels:
        b_in = sum(b for l0, b in beta if abs(l0 - lv) < 1e-3)
        g_in = sum(g.flow for g in gam if abs(g.to - lv) < 1e-3)
        g_out = sum(g.flow for g in gam if abs(g.frm - lv) < 1e-3)
        if b_in + g_in + g_out < 0.05:
            continue
        rows.append([lv, b_in, g_in, g_out])
    r.table(["level keV", "beta in", "gamma in", "out"], rows,
            [".3f", ".4f", ".4f", ".4f"])
    r.line("(142.684 keV is Tc-99m: its out-flow is its own slow decay,")
    r.line(" not part of the Mo-99 data set; 0 keV is the ground state)")
    r.save("companion/ch04/expected/lesson_levels.txt")


def lesson_reach():
    beta, _, gam, _, target = inputs.mo99_scheme()
    memo: dict = {}
    r = Report()
    rows = []
    for lv, b in beta:
        if b < 0.1:
            continue
        p = model.reach_probability(lv, target, gam, memo)
        rows.append([lv, b, p, b * p])
    r.line("Main beta-fed levels: probability of passing through Tc-99m")
    r.table(["level keV", "beta %", "P(reach)", "beta x P %"], rows,
            [".3f", ".2f", ".4f", ".4f"])
    est = model.feeding_estimates(beta, gam, target)
    r.kv("beta feedings, sum", est["beta_total"], ".2f", "%")
    r.line("estimate          as computed  scaled to beta sum 100")
    r.line(f"1 inflow          {est['inflow']:11.2f}  {est['inflow_norm']:22.2f}")
    r.line(f"2 bypass          {est['bypass']:11.2f}  {est['bypass_norm']:22.2f}")
    r.line(f"3 path by path    {est['propagated']:11.2f}  "
           f"{est['propagated_norm']:22.2f}")
    beta2 = [(lv, b + (0.3 if abs(lv - 920.637) < 1e-3 else 0.0))
             for lv, b in beta]
    e2 = model.feeding_estimates(beta2, gam, target)
    r.kv("estimate 3 scaled, beta(920.6) + 0.3", e2["propagated_norm"], ".2f", "%")
    r.save("companion/ch04/expected/lesson_reach.txt")


# ---------------------------------------------------------------- L5, L6
def lesson_twomember():
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    r = Report()
    r.line("Mo-99 -> Tc-99m from a pure parent (per unit A1(0)):")
    r.kv("b (total feeding of Tc-99m)", b, ".4f")
    r.kv("lambda_1, lambda_2", f"{l1:.6f}, {l2:.6f}", unit="1/h")
    rows = []
    for t in (0, 1, 6, 12, 24, 48, 72, 120):
        a1 = math.exp(-l1 * t)
        a2 = daughter_activity(1.0, l1, l2, t, b=b)
        rows.append([t, a1, a2, a2 / a1 if t > 0 else 0.0])
    r.table(["t h", "A1", "A2", "A2/A1"], rows, ["d", ".4f", ".4f", ".4f"])
    lt = 0.2
    r.line()
    r.line("Equal constants (l1 = l2 = 0.2 1/h): limit b A1(0) l t e^{-l t}")
    for t in (1.0, 5.0, 10.0):
        r.kv(f"t = {t:.0f} h: limit form, near-equal 1e-6",
             f"{lt * t * math.exp(-lt * t):.6f}, "
             f"{daughter_activity(1.0, lt, lt * (1 + 1e-6), t):.6f}", width=40)
    r.save("companion/ch04/expected/lesson_twomember.txt")


def lesson_tmax():
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    eta = data.reg("gen_mo99.eta_el")
    tm = model.t_max_daughter(l1, l2)
    r = Report()
    r.kv("t_max, pure parent", tm, ".2f", "h")
    r.kv("A1(t_max), b A1(t_max)", f"{math.exp(-l1 * tm):.4f}, "
         f"{b * math.exp(-l1 * tm):.4f}")
    r.kv("A2(t_max)", daughter_activity(1.0, l1, l2, tm, b=b), ".4f")
    # second elution: 24 h after a complete one, efficiency eta
    a1 = math.exp(-l1 * 24.0)
    a2 = daughter_activity(1.0, l1, l2, 24.0, b=b)
    res = (1 - eta) * a2
    k = b * a1 * l2 / (l2 - l1)
    t_r = model.t_max_residual(l1, l2, b, a1, res)
    ts = np.arange(0.0, 60.0, 0.001)
    grid = daughter_activity(a1, l1, l2, ts, b=b, a2_0=res)
    r.line()
    r.line(f"After an elution with efficiency {eta:.2f}, 24 h after the first")
    r.kv("A1 at this elution", a1, ".4f")
    r.kv("residual A2(0) = (1 - eta) A2(24 h)", res, ".4f")
    r.kv("K A1 = b A1 l2 / (l2 - l1)", k, ".4f")
    r.kv("A2(0) / (K A1)", res / k, ".4f")
    r.kv("t_max < 0 if A2(0)/A1 > b", b, ".4f")
    r.kv("Mo/Tc: residual stays below b A1 if eta >", l1 / l2, ".4f")
    r.kv("t_max, closed form", t_r, ".2f", "h")
    r.kv("t_max, 1 ms grid search", float(ts[int(np.argmax(grid))]), ".2f", "h")
    r.save("companion/ch04/expected/lesson_tmax.txt")
    # figure ch04-tmax: births x time (no own decay), A1, b A1 and A2, 0..48 h
    tt = np.linspace(0.0, 48.0, 193)
    write_csv("diagrams/data/ch04-tmax.csv", ["t", "line", "a1", "ba1", "a2"],
              [[x, b * l2 * x, math.exp(-l1 * x), b * math.exp(-l1 * x),
                daughter_activity(1.0, l1, l2, x, b=b)] for x in tt])


# ---------------------------------------------------------------- L7-L9
def pairs():
    """(parent, daughter, b, unit, T1, T2, l2/l1, regime, t_max, eq)."""
    b_mo = inputs.b_mo_tc()
    spec = [("Mo-99", "Tc-99m", b_mo, "h"), ("Ge-68", "Ga-68", 1.0, "h"),
            ("Sr-82", "Rb-82", 1.0, "min"),
            ("Lu-177m", "Lu-177", inputs.br("Lu-177m", "IT"), "d"),
            ("Te-131m", "Te-131", inputs.br("Te-131m", "IT"), "h"),
            ("Yb-177", "Lu-177", 1.0, "h"), ("Te-131", "I-131", 1.0, "h")]
    out = []
    for p, d, b, u in spec:
        l1, l2 = lam(p, u), lam(d, u)
        reg = model.regime(l1, l2)
        tm = model.t_max_daughter(l1, l2)
        eq = model.equilibrium_ratio(l1, l2, b) if l2 > l1 else float("nan")
        out.append((p, d, b, u, data.half_life(p, u), data.half_life(d, u),
                    l2 / l1, reg, tm, eq))
    return out


def fa_num(x: float, spec: str) -> str:
    return f"[{format(x, spec)}]{{.ltr}}"


def nuc_tex(n: str) -> str:
    """'Tc-99m' -> '^{99m}\\mathrm{Tc}' (for inline math)."""
    el, a = n.split("-")
    return "^{" + a + r"}\mathrm{" + el + "}"


def write_gen(rows) -> None:
    out = ["<!-- GENERATED by companion/ch04/lessons.py; do not edit. -->\n\n",
           "| مادر → دختر | $T_1$ | $T_2$ | $\\lambda_2/\\lambda_1$ | $b$ | رژیم "
           "| $t_\\mathrm{max}$ | $K$ |\n",
           # widths: the units must stay beside their numbers in print
           "|" + "|".join(":" + "-" * n for n in (49, 18, 22, 17, 14, 23, 24, 14)) + "|\n"]
    for p, d, b, u, t1, t2, q, reg, tm, eq in rows:
        eqs = fa_num(eq, ".3f") if not math.isnan(eq) else "—"
        h1, h2 = data.nuc(p)["half_life"], data.nuc(d)["half_life"]
        # the tiny factor rounds a trailing 5 up (270.95 d prints as 271 d)
        v1, v2 = h1["value"] * (1 + 1e-12), h2["value"] * (1 + 1e-12)
        pair = "$" + nuc_tex(p) + r"\to{}" + nuc_tex(d) + "$"
        out.append(f"| {pair} | [{v1:.4g} {h1['unit']}]{{.ltr}} | "
                   f"[{v2:.3g} {h2['unit']}]{{.ltr}} | "
                   f"{fa_num(q, '.0f' if q >= 1000 else '.3g' if q > 0.01 else '.2g')} | "
                   f"{fa_num(b, '.3g')} | {REGIME_FA[reg]} | "
                   f"[{tm:.4g} {u}]{{.ltr}} | {eqs} |\n")
    out.append("\n: هفت جفت مادر و دختر این فصل و رژیم هر کدام. اگر $\\lambda_2/\\lambda_1$ از یک "
               "بزرگ‌تر باشد، دختر با مادر به تعادل می‌رسد و نسبت تعادل $K$ معنا دارد. {#tbl-ch04-pairs}\n")
    path = os.path.join(ROOT, "chapters", "04", "_04-gen-pairs.qmd")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(out))


def lesson_pairs():
    rows = pairs()
    r = Report()
    r.table(["parent", "daughter", "b", "l2/l1", "regime", "t_max", "A2/A1 eq",
             "unit"],
            [[p, d, b, q, reg, tm, "-" if math.isnan(eq) else eq, u]
             for p, d, b, u, _, _, q, reg, tm, eq in rows],
            ["s", "s", ".4f", ".4g", "s", ".4g", ".4f", "s"])
    l1, l2 = lam("Mo-99", "h"), lam("Tc-99m", "h")
    r.kv("Mo-99/Tc-99m: time to 95 % of eq.",
         model.time_to_fraction(l1, l2, 0.95), ".1f", "h")
    r.kv("Mo-99/Tc-99m: time to 99 % of eq.",
         model.time_to_fraction(l1, l2, 0.99), ".1f", "h")
    r.save("companion/ch04/expected/lesson_pairs.txt")
    write_gen(rows)
    write_csv("diagrams/data/ch04-regime-axis.csv", ["i", "x"],
              [[i, math.log10(q)] for i, (_, _, _, _, _, _, q, _, _, _)
               in enumerate(rows)])
    cases = {"tr": ("Mo-99", "Tc-99m", inputs.b_mo_tc(), "h", 120.0),
             "se": ("Ge-68", "Ga-68", 1.0, "h", 8.0),
             "no": ("Yb-177", "Lu-177", 1.0, "h", 48.0)}
    for tag, (p, d, b, u, t_end) in cases.items():
        l1, l2 = lam(p, u), lam(d, u)
        ts = np.linspace(0.0, t_end, 241)
        a1 = np.exp(-l1 * ts)
        a2 = daughter_activity(1.0, l1, l2, ts, b=b)
        write_csv(f"diagrams/data/ch04-regimes-{tag}.csv", ["t", "a1", "a2"],
                  [[ts[k], a1[k], max(a2[k], 1e-6)] for k in range(len(ts))])


def lesson_ingrowth():
    l1, l2 = lam("Ge-68", "min"), lam("Ga-68", "min")
    r = Report()
    r.line("Ge-68/Ga-68: Ga-68 regrowth after a complete elution")
    r.table(["hours", "fraction of equilibrium"],
            [[h, float(model.approach_fraction(l1, l2, 60.0 * h))]
             for h in (1, 2, 3, 4, 5, 7, 14)], ["d", ".3f"])
    r.kv("time to 50 %", model.time_to_fraction(l1, l2, 0.5), ".2f", "min")
    r.kv("equilibrium A2/A1 - 1", model.equilibrium_ratio(l1, l2) - 1, ".2e")
    r.kv("lambda_1 / lambda_2", l1 / l2, ".2e")
    t7 = 420.0
    k = model.equilibrium_ratio(l1, l2)
    exact = k * (1 - math.exp(-(l2 - l1) * t7)) * math.exp(-l1 * t7)
    approx = 1 - math.exp(-l2 * t7)
    r.line()
    r.line("Secular approximation, Ga at 7 h (per unit A1(0)):")
    r.kv("exact K F(t) e^{-l1 t}", exact, ".6f")
    r.kv("approx 1 - e^{-l2 t}", approx, ".6f")
    r.kv("relative difference", approx / exact - 1, ".1e")
    r.kv("Ge-68 left after 7 d", math.exp(-l1 * 7 * 1440), ".4f")
    # a pair with l1/l2 = 0.01 at t = 3 T2
    x = 0.01
    lt = 3 * math.log(2)
    kx = 1 / (1 - x)
    ex = kx * (1 - math.exp(-(1 - x) * lt)) * math.exp(-x * lt)
    r.line("Pair with l1/l2 = 0.01 at t = 3 T2 (per unit A1(0)):")
    r.kv("exact", ex, ".5f")
    r.kv("approx, A1 constant", 1 - math.exp(-lt), ".5f")
    r.kv("approx, A1(t)", (1 - math.exp(-lt)) * math.exp(-x * lt), ".5f")
    r.save("companion/ch04/expected/lesson_ingrowth.txt")
    # universal ingrowth curve: F against t/T2 for the three generators
    pairs3 = [("Mo-99", "Tc-99m", "h"), ("Ge-68", "Ga-68", "min"),
              ("Sr-82", "Rb-82", "min")]
    pts = []
    for i in range(0, 161):
        u = i * 0.05
        row = [u]
        for p_, d_, un in pairs3:
            a, b_ = lam(p_, un), lam(d_, un)
            t2 = math.log(2) / b_
            row.append(float(model.approach_fraction(a, b_, u * t2)))
        pts.append(row)
    write_csv("diagrams/data/ch04-universal.csv", ["u", "mo", "ge", "sr"], pts)


def lesson_principle():
    """The three generators side by side: K - 1, approach times, ageing."""
    gens = [("Ge-68", "Ga-68", "min", 1.0), ("Sr-82", "Rb-82", "min", 1.0),
            ("Mo-99", "Tc-99m", "h", inputs.b_mo_tc())]
    r = Report()
    r.line("Three generators: equilibrium and approach times")
    rows = []
    for p_, d_, un, b in gens:
        l1, l2 = lam(p_, un), lam(d_, un)
        k = model.equilibrium_ratio(l1, l2, b)
        ts = [model.time_to_fraction(l1, l2, f) for f in (0.5, 0.9, 0.99)]
        rows.append([f"{p_}/{d_}", f"{k / b - 1:.2e}", f"{l1 / l2:.2e}",
                     un] + [f"{t:.2f}" for t in ts])
    r.table(["pair", "K/b - 1", "l1/l2", "unit", "t50", "t90", "t99"],
            rows, ["s", "s", "s", "s", "s", "s", "s"])
    l1d = lam("Ge-68", "d")
    l1, l2 = lam("Ge-68", "min"), lam("Ga-68", "min")
    k = model.equilibrium_ratio(l1, l2)
    r.line()
    r.line("Ga-68 on a 1.85 GBq column (MBq), complete elution before:")
    rows = []
    for age in (0, 274):
        a1 = 1850.0 * math.exp(-l1d * age)
        rows.append([age, a1] + [k * a1 * float(model.approach_fraction(
            l1, l2, 60.0 * h)) for h in (1, 3, 7)])
    r.table(["age d", "Ge-68", "Ga 1 h", "Ga 3 h", "Ga 7 h"], rows,
            ["d", ".0f", ".0f", ".0f", ".0f"])
    r.save("companion/ch04/expected/lesson_principle.txt")


def lesson_transient():
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    k = model.equilibrium_ratio(l1, l2, b)
    r = Report()
    r.line("Mo-99/Tc-99m: A2/A1 on the column for three starting ratios")
    rows = []
    for t in (0, 6, 12, 24, 48, 72):
        q = math.exp(-(l2 - l1) * t)
        rows.append([t] + [k * (1 - q) + s * q for s in (0.0, 0.133, 1.2)])
    r.table(["t h", "start 0", "start 0.133", "start 1.2"], rows,
            ["d", ".4f", ".4f", ".4f"])
    r.kv("K (all three tend to it)", k, ".4f")
    r.kv("K/b - 1 = l1/(l2 - l1)", k / b - 1, ".4f")
    r.save("companion/ch04/expected/lesson_transient.txt")


# ---------------------------------------------------------------- L10-L12
def lesson_three():
    l1, l2 = lam("Mo-99", "h"), lam("Tc-99m", "h")
    l3 = lam("Tc-99", "h")
    b, it = inputs.b_mo_tc(), inputs.br("Tc-99m", "IT")
    r = Report()
    r.line("Mo-99 -> Tc-99m -> Tc-99: atoms per initial Mo-99 atom")
    r.line("N3 by the hand formula (l3 = 0) and by the exact chain")
    rows = []
    for t in (6.0, 24.0, 72.0):
        n1 = math.exp(-l1 * t)
        n2 = b * l1 / (l2 - l1) * (math.exp(-l1 * t) - math.exp(-l2 * t))
        n3h = 1.0 - n1 - n2            # every atom is in one of the three
        ex = model.bateman_analytic([l1, l2, l3], 1.0, t, [b, it])
        # direct beta to Tc-99 ground (1 - b) also ends in member 3
        mat = model.chain_matrix([l1, l2, l3], [(0, 1, b), (0, 2, 1 - b),
                                                (1, 2, it)])
        nx = model.solve_expm(mat, [1.0, 0.0, 0.0], t)
        rows.append([t, n1, n2, n3h, nx[2], n3h / n2])
    r.table(["t h", "N1", "N2", "N3 hand", "N3 exact", "N3/N2"], rows,
            [".0f", ".5f", ".5f", ".5f", ".5f", ".2f"])
    r.kv("lambda_3 (Tc-99)", l3, ".3e", "1/h")
    # carrier mass per GBq of Tc-99m eluted 24 h after a complete elution
    ratio24 = rows[1][3] / rows[1][2]
    n_m, m_m, _ = atoms_in(1e9, "Tc-99m")
    r.line()
    r.line("Per 1 GBq of Tc-99m, 24 h after a complete elution:")
    r.kv("Tc-99m atoms, mass", f"{n_m:.3e}, {m_m:.2f} ng")
    r.kv("Tc-99 atoms, mass", f"{ratio24 * n_m:.3e}, "
         f"{ratio24 * n_m * 99 / NA * 1e9:.2f} ng")
    r.kv("all Tc, mass", (1 + ratio24) * n_m * 99 / NA * 1e9, ".2f", "ng")
    # effect of a residual: elution at 24 h with eta, next elution 24 h later
    eta = data.reg("gen_mo99.eta_el")
    mat = model.chain_matrix([l1, l2, l3], [(0, 1, b), (0, 2, 1 - b),
                                            (1, 2, it)])
    n24 = model.solve_expm(mat, [1.0, 0.0, 0.0], 24.0)
    left = [n24[0], (1 - eta) * n24[1], (1 - eta) * n24[2]]
    n48 = model.solve_expm(mat, left, 24.0)
    r.kv(f"N3/N2 at 48 h after eta = {eta:.2f} at 24 h", n48[2] / n48[1], ".2f")
    # the same wash every day: the ratio before each wash settles
    n, seq = np.array([1.0, 0.0, 0.0]), []
    for _ in range(7):
        n = model.solve_expm(mat, n, 24.0)
        seq.append(n[2] / n[1])
        n = np.array([n[0], (1 - eta) * n[1], (1 - eta) * n[2]])
    r.line(f"N3/N2 before each daily wash, eta = {eta:.2f}:")
    r.line("  " + ", ".join(f"{x:.2f}" for x in seq))
    r.line()
    r.line("Tc-99m beta branch to Ru-99 (it never becomes Tc-99):")
    bb = inputs.br("Tc-99m", "B-")
    r.kv("branch", bb, ".1e")
    lost = bb * (1.0 - rows[2][1] - rows[2][2]
                 - (1.0 - b) * (1.0 - rows[2][1]))
    r.kv("atoms lost that way in 72 h, per Mo-99 atom", lost, ".1e")
    r.kv("N3 at 72 h without and with the branch",
         f"{rows[2][3]:.6f}, {rows[2][4]:.6f}")
    r.save("companion/ch04/expected/lesson_three.txt")


def lesson_coeffs():
    lams = [lam("Te-131m", "h"), lam("Te-131", "h"), lam("I-131", "h")]
    names = ["Te-131m", "Te-131", "I-131"]
    br = [inputs.br("Te-131m", "IT"), 1.0]
    c = model.bateman_coeffs(lams, br)
    r = Report()
    r.line("Chain Te-131m -(IT)-> Te-131 -> I-131 (only the IT branch):")
    r.line("N_k(t) / N_1(0) = sum_i c[k][i] exp(-lambda_i t)")
    r.table(["member", "c[k][1]", "c[k][2]", "c[k][3]"],
            [[names[k]] + c[k] for k in range(3)],
            ["s", ".5e", ".5e", ".5e"])
    t = 24.0
    rec = [sum(c[k][i] * math.exp(-lams[i] * t) for i in range(3))
           for k in range(3)]
    prod = model.bateman_analytic(lams, 1.0, t, br)
    r.line()
    r.table(["member", "recursion, 24 h", "product formula, 24 h"],
            [[names[k], rec[k], float(prod[k])] for k in range(3)],
            ["s", ".6e", ".6e"])
    # superposition: the direct beta branch Te-131m -> I-131 (b = 0.741)
    bd = inputs.br("Te-131m", "B-")
    l1, l3 = lams[0], lams[2]
    direct = bd * l1 / (l3 - l1) * (math.exp(-l1 * t) - math.exp(-l3 * t))
    mat = model.chain_matrix(lams, [(0, 1, br[0]), (0, 2, bd), (1, 2, 1.0)])
    full = model.solve_expm(mat, [1.0, 0.0, 0.0], t)
    r.line()
    r.line("I-131 atoms at 24 h per initial Te-131m atom (superposition):")
    r.kv("IT path (via Te-131)", rec[2], ".5f")
    r.kv("direct beta path, two-member", direct, ".5f")
    r.kv("sum", rec[2] + direct, ".5f")
    r.kv("whole network, matrix exponential", full[2], ".5f")
    r.save("companion/ch04/expected/lesson_coeffs.txt")


def lesson_matrix():
    l1, l2 = lam("Mo-99", "h"), lam("Tc-99m", "h")
    b = inputs.b_mo_tc()
    m2 = model.chain_matrix([l1, l2], [(0, 1, b)])
    (e1, v1), (e2, v2) = model.eigen_2x2_lower(l1, l2, b)
    r = Report()
    r.line("Matrix of the Mo-99/Tc-99m pair (1/h):")
    for row in m2:
        r.line("  [" + "  ".join(f"{x: .6f}" for x in row) + " ]")
    r.kv("eigenvalue 1, eigenvector", f"{e1:.6f}, ({v1[0]:.0f}, {v1[1]:.6f})")
    r.kv("eigenvalue 2, eigenvector", f"{e2:.6f}, ({v2[0]:.0f}, {v2[1]:.0f})")
    w, _ = np.linalg.eig(m2)
    r.kv("numpy eigenvalues", ", ".join(f"{x:.6f}" for x in sorted(w)))
    t = 24.0
    nx = model.solve_expm(m2, [1.0, 0.0], t)
    an = b * l1 / (l2 - l1) * (math.exp(-l1 * t) - math.exp(-l2 * t))
    r.kv("N2(24 h): expm, analytic", f"{nx[1]:.10f}, {an:.10f}")
    # augmented matrix: constant production R = 1 atom/h into member 1
    ls = [lam("Yb-177", "h"), lam("Lu-177", "h")]
    a = model.with_source(model.chain_matrix(ls, [(0, 1, 1.0)]), [1.0, 0.0])
    n24 = model.solve_expm(a, [0.0, 0.0, 1.0], 24.0)
    r.line()
    r.line("Augmented matrix, R = 1 atom/h into Yb-177, 24 h:")
    r.kv("N(Yb-177), R/l1 (1 - e^-l1 t)", f"{n24[0]:.6f}, "
         f"{(1 - math.exp(-ls[0] * 24)) / ls[0]:.6f}")
    l1y, l2y = ls
    cf = ((1 - math.exp(-l2y * 24)) / l2y
          - (math.exp(-l1y * 24) - math.exp(-l2y * 24)) / (l2y - l1y))
    r.kv("N(Lu-177): expm, source formula", f"{n24[1]:.6f}, {cf:.6f}")
    r.save("companion/ch04/expected/lesson_matrix.txt")


# ---------------------------------------------------------------- L13
def lesson_euler():
    l1, l2 = lam("Sr-82", "min"), lam("Rb-82", "min")
    t_end = 12.0
    exact = daughter_activity(1.0, l1, l2, t_end)          # A2 at 12 min
    r = Report()
    r.line("Sr-82 -> Rb-82 from a clean column, A2 at 12 min (A1(0) = 1)")
    r.kv("exact (Bateman)", exact, ".6f")
    r.kv("stability limit 2/lambda_2", 2 / l2, ".3f", "min")
    rows = []
    for h in (0.1, 1.0, 2.0, 3.0, 4.0):
        steps = int(round(t_end / h))
        n0 = [1.0 / l1, 0.0]                               # atoms
        ex = model.euler_chain([l1, l2], n0, h, steps)
        im = model.euler_chain([l1, l2], n0, h, steps, implicit=True)
        rows.append([h, 1 - l2 * h, l2 * ex[1], l2 * im[1]])
    r.table(["h min", "1 - l2 h", "explicit A2", "implicit A2"], rows,
            [".1f", ".3f", ".4f", ".4f"])
    r.save("companion/ch04/expected/lesson_euler.txt")
    # figure: explicit Euler paths, h = 1, 3, 4 min, and the exact curve
    ts = np.linspace(0.0, 24.0, 241)
    out = [[x, daughter_activity(1.0, l1, l2, x)] for x in ts]
    write_csv("diagrams/data/ch04-euler-exact.csv", ["t", "a2"], out)
    for h in (1.0, 3.0, 4.0):
        n = [1.0 / l1, 0.0]
        pts = [[0.0, 0.0]]
        for k in range(int(round(24.0 / h))):
            n = model.euler_chain([l1, l2], n, h, 1)
            pts.append([(k + 1) * h, l2 * n[1]])
        write_csv(f"diagrams/data/ch04-euler-h{int(h)}.csv", ["t", "a2"], pts)


# ---------------------------------------------------------------- L15, L16
def lesson_periodic():
    r = Report()
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    eta = data.reg("gen_mo99.eta_el")
    tau = data.reg("gen_mo99.elution_interval_h")
    k = b * l2 / (l2 - l1)
    q = math.exp(-(l2 - l1) * tau)
    r_star, seq = model.periodic_ratio(l1, l2, b, eta, tau, r0=0.0, n=6)
    r.line(f"Mo-99/Tc-99m, elution every {tau:.0f} h, eta = {eta:.2f}:")
    r.kv("K = b l2/(l2 - l1)", k, ".4f")
    r.kv("q = exp(-(l2 - l1) tau)", q, ".5f")
    r.line("r_k = A2/A1 on the column just before elution k (clean at t=0)")
    r.table(["k", "r_k", "eluted eta r_k"],
            [[i + 1, x, eta * x] for i, x in enumerate(seq[1:])],
            ["d", ".5f", ".5f"])
    r.kv("fixed point r*", r_star, ".5f")
    r.kv("convergence factor (1 - eta) q", (1 - eta) * q, ".5f")
    l1g, l2g = lam("Ge-68", "h"), lam("Ga-68", "h")
    eg = data.reg("gen_ge68.eta_el")
    r.line()
    r.line(f"Ge-68/Ga-68, eta = {eg:.2f}: eluted per elution / A1")
    rows = []
    for tau_g in (1.0, 2.0, 3.0, 4.0, 6.0, 24.0):
        rs, _ = model.periodic_ratio(l1g, l2g, 1.0, eg, tau_g)
        rows.append([tau_g, rs, eg * rs, eg * rs * 24.0 / tau_g])
    r.table(["tau h", "r*", "eluted", "eluted per day"], rows,
            [".0f", ".4f", ".4f", ".3f"])
    r.kv("limit tau -> 0 (all production), per day", 24 * l2g, ".3f")
    x2 = (1 - eg) * math.exp(-(l2g - l1g) * 2.0)
    r.kv("Ga 2 h: (1 - eta) q", x2, ".4f")
    r.kv("Ga 2 h: elutions until (1-eta)^n q^n < 0.01",
         math.ceil(math.log(0.01) / math.log(x2)), "d")
    r.save("companion/ch04/expected/lesson_periodic.txt")
    # figure: Ga-68 on a Ge-68 column (A1 = 1) eluted every 2 h from
    # equilibrium; the tops fall to the periodic steady state r*(2 h)
    el = [2.0 * k for k in range(0, 7)]
    _, grid = model.simulate_column(1.0, model.column_equilibrium(
        1.0, l1g, l2g), l1g, l2g, el, eg, 14.0, n_grid=560)
    write_csv("diagrams/data/ch04-periodic.csv", ["t", "a2"],
              [[t, a2] for t, _, a2 in grid])
    rs2, seq2 = model.periodic_ratio(l1g, l2g, 1.0, eg, 2.0,
                                     r0=model.equilibrium_ratio(l1g, l2g), n=6)
    r = Report()
    r.line("Ge-68/Ga-68 eluted every 2 h from equilibrium (figure data):")
    r.table(["k", "r_k before elution k"], [[i + 1, x] for i, x in enumerate(seq2)],
            ["d", ".4f"])
    r.kv("fixed point r*(2 h)", rs2, ".4f")
    r.save("companion/ch04/expected/lesson_periodic_ga.txt")


def lesson_continuous():
    l1, l2 = lam("Sr-82", "min"), lam("Rb-82", "min")
    kf = data.reg("gen_sr82.removal_rate_per_min")        # 1/min, A-070
    r = Report()
    r.line("Sr-82/Rb-82 under constant flow, removal constant k = 1.0 1/min")
    r.line("(column at equilibrium when the flow starts; A1 = 1)")
    a_inf = model.steady_column(1.0, l2, kf)
    rows = []
    for t in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0):
        a2 = a_inf + (1.0 - a_inf) * math.exp(-(l2 + kf) * t)
        rows.append([t, a2, kf * a2])
    r.table(["t min", "A2 on column", "activity out per min"], rows,
            [".1f", ".4f", ".4f"])
    r.kv("steady A2 = l2/(l2 + k)", a_inf, ".4f")
    r.kv("share leaving k/(l2 + k)", kf / (l2 + kf), ".4f")
    r.kv("time constant 1/(l2 + k)", 1 / (l2 + kf), ".3f", "min")
    tau = data.reg("gen_sr82.transit_s") / 60.0
    surv = math.exp(-l2 * tau)
    p = l2 + kf
    r.line()
    r.line("Infusion of duration T from a column at equilibrium (A1 = 1):")
    total = lambda tt: kf * (a_inf * tt + (1 - a_inf)         # noqa: E731
                             * (1 - math.exp(-p * tt)) / p)
    r.table(["T min", "activity out", "reaching patient"],
            [[tt, total(tt), total(tt) * surv] for tt in (0.5, 1.0, 2.0, 3.0)],
            [".1f", ".4f", ".4f"])
    r.kv("out in minute 1, 2, 3, 4", ", ".join(
        f"{total(m) - total(m - 1):.2f}" for m in (1, 2, 3, 4)))
    r.kv("transit survival (30 s)", surv, ".3f")
    r.line()
    r.line("Flow twice as fast (k = 2 1/min), share reaching the patient:")
    one = kf / (l2 + kf) * surv
    tube30 = 2 * kf / (l2 + 2 * kf) * surv
    tube15 = 2 * kf / (l2 + 2 * kf) * math.exp(-l2 * tau / 2)
    r.kv("k = 1, tube 30 s", one, ".3f")
    r.kv("tube time kept at 30 s", f"{tube30:.3f}, {tube30 / one:.2f} times")
    r.kv("tube time halved to 15 s", f"{tube15:.3f}, {tube15 / one:.2f} times")
    r.save("companion/ch04/expected/lesson_continuous.txt")


# ---------------------------------------------------------------- L17, L18
def lesson_eluate_ratio():
    l2 = lam("Ga-68", "min")
    r = Report()
    r.line("Ge-68/Ga-68 activity ratio in an eluate: growth after elution")
    r.table(["hours after elution", "ratio / ratio at elution"],
            [[h, math.exp(l2 * 60.0 * h)] for h in (0.5, 1, 2, 3, 6)],
            [".1f", ".2f"])
    r.save("companion/ch04/expected/lesson_eluate_ratio.txt")


def lesson_breakthrough():
    l1g, l2g = lam("Ge-68", "min"), lam("Ga-68", "min")
    l1s, l2s = lam("Sr-82", "min"), lam("Rb-82", "min")
    d_rb, d_sr82, d_sr85 = data.reg("gen_sr82.dose_coeff_uSv")
    r = Report()
    r.line("Growth of the breakthrough ratio after elution, e^{(l2 - l1) t}")
    r.kv("Ge-68/Ga-68, per hour", math.exp((l2g - l1g) * 60), ".3f")
    r.kv("Sr-82/Rb-82, per minute", math.exp((l2s - l1s) * 1.0), ".3f")
    r.kv("Sr-82/Rb-82, after 30 s transit", math.exp((l2s - l1s) * 0.5), ".3f")
    r.line()
    r.line("Dose-equivalence ratio (adult effective dose coefficients):")
    r.kv("Rb-82", d_rb, ".1f", "uSv/MBq")
    r.kv("Sr-82, Sr-85", f"{d_sr82:.1f}, {d_sr85:.1f}", unit="uSv/kBq")
    r.kv("Sr-82 ratio for equal dose", d_rb / d_sr82, ".3f", "kBq/MBq")
    r.kv("Sr-85 ratio for equal dose", d_rb / d_sr85, ".3f", "kBq/MBq")
    x_e = data.reg("gen_ge68.breakthrough_teaching")
    k = model.equilibrium_ratio(l1g, l2g)
    r.line()
    r.line(f"Ge-68/Ga-68 eluate, teaching X at elution {x_e:.0e}:")
    rows = []
    for h in (1, 3, 6, 9, 12, 24, 48):
        dl = (l2g - l1g) * 60 * h
        free = x_e * math.exp(dl)
        rows.append([h, free, model.breakthrough_with_regrowth(x_e, k, dl)])
    r.table(["hours", "X without regrowth", "X with regrowth"], rows,
            ["d", ".3e", ".3e"])
    t1 = math.log(1 + 0.01 / (k * x_e)) / (l2g - l1g) / 60
    r.kv("regrowth correction reaches 1 % after", t1, ".1f", "h")
    r.kv("limit of X (= 1/K)", 1 / k, ".5f")
    r.save("companion/ch04/expected/lesson_breakthrough.txt")
    ts = np.linspace(0.0, 6.0, 61)
    write_csv("diagrams/data/ch04-breakthrough.csv", ["t", "ge"],
              [[x, math.exp((l2g - l1g) * 60 * x)] for x in ts])


# [start: storage]
def storage_bisection(amps, lams, f, t_hi, steps):
    """Time for sum(a e^{-l t}) to fall to f of its start, by bisection.
    Prints the bracket, to show how it shrinks (halves each step)."""
    a0 = sum(amps)
    psi = lambda t: sum(a * math.exp(-x * t)              # noqa: E731
                        for a, x in zip(amps, lams)) / a0 - f
    lo, hi, log = 0.0, t_hi, []
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if psi(mid) > 0:        # still above the target: root is later
            lo = mid
        else:
            hi = mid
        log.append((lo, hi))
    return 0.5 * (lo + hi), log
# [end: storage]


def lesson_impurity():
    r = Report()
    l85, l82 = lam("Sr-85", "d"), lam("Sr-82", "d")
    lm, lp = lam("Lu-177m", "d"), lam("Lu-177", "d")
    r.line("Impurity/product activity ratio of two free decays:")
    r.kv("Sr-85/Sr-82: growth rate l82 - l85", l82 - l85, ".5f", "1/d")
    r.kv("  doubling time ln2/(l82 - l85)", math.log(2) / (l82 - l85), ".1f", "d")
    r.kv("Lu-177m/Lu-177: growth in 14 d", math.exp((lp - lm) * 14), ".3f")
    r.line()
    f = data.reg("chains04.storage_fraction")
    t, log = storage_bisection([1.0], [lp], f, 200.0, 12)
    r.line(f"Storage of pure Lu-177 to {f:.0e} of the start (bisection, days):")
    r.table(["step", "lower", "upper"],
            [[i + 1, a, b] for i, (a, b) in enumerate(log)][:8],
            ["d", ".3f", ".3f"])
    r.kv("after 12 steps", t, ".3f", "d")
    r.kv("closed form ln(1/f)/lambda", math.log(1 / f) / lp, ".3f", "d")
    ratio0 = data.reg("chains04.lu177m_ratio_eob")
    b_it = inputs.br("Lu-177m", "IT")
    r.kv("crossover ln(1/rho0)/(lp - lm)", math.log(1 / ratio0) / (lp - lm),
         ".1f", "d")
    r.line()
    r.line(f"Lu-177 with Lu-177m (EOB ratio {ratio0:.1e}), days to f:")
    rows = []
    for ff in (f, f / 100):
        t_free, _ = storage_bisection([1.0, ratio0], [lp, lm], ff, 4000.0, 50)
        amps, lams = model.fed_amplitudes(1.0, ratio0, lp, lm, b_it)
        t_fed, _ = storage_bisection(amps, lams, ff, 4000.0, 50)
        approx = math.log((1 + model.equilibrium_ratio(lm, lp, b_it))
                          * ratio0 / (ff * (1 + ratio0))) / lm
        valid = approx > math.log(1 / ff) / lp      # impurity must dominate
        rows.append([f"{ff:.0e}", t_free, t_fed,
                     f"{approx:.1f}" if valid else "not valid"])
    r.table(["f", "free decays", "with IT feeding", "small-f formula"], rows,
            ["s", ".1f", ".1f", "s"])
    r.save("companion/ch04/expected/lesson_impurity.txt")


# ---------------------------------------------------------------- L19-L21
def lesson_doses():
    l1, l2 = lam("Ge-68", "min"), lam("Ga-68", "min")
    durs, y_dc, eta_post, a_inj = inputs.ga_chain()
    eta = data.reg("gen_ge68.eta_el")
    dt = data.reg("ga68.injection_interval_min")
    t_chain = sum(durs)
    r = Report()
    r.line("One elution at equilibrium, Ga-68 chain (A-061, A-062):")
    r.kv("chain time elution -> release", t_chain, ".0f", "min")
    r.kv("chain factor eta y e^{-l2 t}", eta * y_dc * math.exp(-l2 * t_chain), ".4f")
    c0 = a_inj / eta_post * math.exp(l2 * 5.0)
    g = math.exp(l2 * dt)
    r.kv("first dose cost w0 (5 min after release)", c0, ".1f", "MBq")
    r.kv("growth per interval g = e^{l2 dt}", g, ".4f")
    rows = []
    for a_cal in (1850.0, 3700.0, 918.0):
        a2 = model.column_equilibrium(a_cal, l1, l2)
        a_rel = a2 * eta * y_dc * math.exp(-l2 * t_chain)
        n = model.doses_closed(a_rel, c0, g)
        used = c0 * (g ** n - 1) / (g - 1)
        rows.append([a_cal, a_rel, n, used, a_rel - used])
    r.table(["Ge-68 MBq", "A_rel MBq", "doses", "used MBq", "left MBq"], rows,
            [".0f", ".1f", "d", ".1f", ".1f"])
    r.line()
    r.line("Doubling the generator: continuous dose count n_c = ln(1+x)/ln g")
    rows = []
    for dtt in (dt, dt / 2):
        gg = math.exp(l2 * dtt)
        nn = []
        for a_cal in (1850.0, 3700.0):
            a_rel = model.column_equilibrium(a_cal, l1, l2) * eta * y_dc \
                * math.exp(-l2 * t_chain)
            x = a_rel * (gg - 1) / c0
            nn.append((math.log1p(x) / math.log(gg),
                       model.doses_closed(a_rel, c0, gg)))
        rows.append([dtt, gg, nn[0][0], nn[1][0], nn[0][1], nn[1][1],
                     math.log(2) / math.log(gg)])
    r.table(["dt min", "g", "n_c 1.85", "n_c 3.70", "n 1.85", "n 3.70",
             "ln2/ln g"], rows,
            [".1f", ".4f", ".2f", ".2f", "d", "d", ".2f"])
    r.save("companion/ch04/expected/lesson_doses.txt")


def lesson_life():
    l1d = lam("Ge-68", "d")
    l2 = lam("Ga-68", "min")
    durs, y_dc, eta_post, a_inj = inputs.ga_chain()
    eta = data.reg("gen_ge68.eta_el")
    dt = data.reg("ga68.injection_interval_min")
    c0 = a_inj / eta_post * math.exp(l2 * 5.0)
    g = math.exp(l2 * dt)
    f_chain = eta * y_dc * math.exp(-l2 * sum(durs))
    shelf_d = data.reg("gen_ge68.shelf_life_months") * 365.25 / 12
    r = Report()
    r.line("Activity criterion: one elution at equilibrium must serve n")
    r.line("patients (n doses from one batch, eq-ch04-doses)")
    rows = []
    for a_cal in (1850.0, 3700.0):
        for n in (1, 2, 3, 4):
            need_rel = c0 * (g ** n - 1) / (g - 1)        # release activity
            need_col = need_rel / f_chain                 # Ga-68 on column
            t_life = model.useful_life(a_cal, l1d, need_col)
            rows.append([a_cal, n, need_col, t_life, t_life / 30.4375])
    r.table(["A_cal MBq", "n", "Ga-68 needed MBq", "days", "months"], rows,
            [".0f", "d", ".0f", ".0f", ".1f"])
    # the table holds for a FULL column; later washes start lower
    l1m = lam("Ge-68", "min")
    need2 = c0 * (g ** 2 - 1) / (g - 1) / f_chain
    q = math.exp(-(l2 - l1m) * 90.0)
    level, seq = 1.0, []
    for _ in range(4):
        seq.append(level)
        level = (1.0 - q) + (1 - eta) * q * level
    r.line("Washes 90 min apart, 1.85 GBq: Ga-68 before each wash as a share of")
    r.line("a full column, and the days until that wash no longer serves two:")
    r.table(["wash", "share", "days"],
            [[i + 1, x, model.useful_life(1850.0 * x, l1d, need2)]
             for i, x in enumerate(seq)], ["d", ".3f", ".0f"])
    r.line()
    r.kv("label shelf life", shelf_d, ".0f", "d")
    r.kv("activity binds first if A_cal/A_need <", 2 ** (shelf_d / data.half_life(
        "Ge-68", "d")), ".2f")
    r.line()
    r.line("Days of life lost by asking one more patient per elution:")
    r.table(["n -> n+1", "need ratio", "days lost"],
            [[f"{n} -> {n + 1}", (g ** (n + 1) - 1) / (g ** n - 1),
              math.log((g ** (n + 1) - 1) / (g ** n - 1)) / l1d]
             for n in (1, 2, 3, 4, 8)], ["s", ".3f", ".0f"])
    r.kv("large-n limit ln g / lambda_1", math.log(g) / l1d, ".0f", "d")
    r.save("companion/ch04/expected/lesson_life.txt")


def lesson_irradiation():
    l1, l2 = lam("Yb-177", "h"), lam("Lu-177", "h")
    t_irr = data.reg("chains04.irradiation_h")
    s1 = 1 - math.exp(-l1 * t_irr)
    n1 = s1 / l1                                  # R = 1 atom per hour
    n2 = (1 - math.exp(-l2 * t_irr)) / l2 - (math.exp(-l1 * t_irr)
                                             - math.exp(-l2 * t_irr)) / (l2 - l1)
    a1, a2 = l1 * n1, l2 * n2
    tm = model.t_max_residual(l1, l2, 1.0, a1, a2)
    ts = np.arange(0.0, 48.0, 0.001)
    grid = daughter_activity(a1, l1, l2, ts, a2_0=a2)
    r = Report()
    r.line(f"Yb-176(n,g)Yb-177 -> Lu-177, R = 1 atom/h, {t_irr:.0f} h:")
    r.kv("saturation factor of Yb-177", s1, ".5f")
    r.kv("A(Yb-177) at EOB, per h", a1, ".5f")
    r.kv("A(Lu-177) at EOB, per h", a2, ".5f")
    r.kv("N(Lu-177) at EOB, atoms", n2, ".4f")
    r.kv("t_max after EOB, closed form", tm, ".2f", "h")
    r.kv("t_max after EOB, 1 ms grid", float(ts[int(np.argmax(grid))]), ".2f", "h")
    r.kv("A2(t_max) / A2(EOB)", float(daughter_activity(a1, l1, l2, tm,
                                                         a2_0=a2)) / a2, ".3f")
    phi = data.reg("hrr_anl.flux_leu_bol")[4]          # trap average, thermal
    l2s = l2 / 3600.0
    r.kv("trap-average thermal flux", phi, ".4e", "1/(cm2 s)")
    r.kv("sigma at which sigma phi = lambda(Lu-177)", l2s / phi * 1e24, ".0f",
         "b")
    # short-irradiation limit: t_max after EOB tends to the pure precursor
    for ti in (0.5, 2.0, 24.0):
        aa1 = 1 - math.exp(-l1 * ti)
        nn2 = (1 - math.exp(-l2 * ti)) / l2 - (math.exp(-l1 * ti)
                                               - math.exp(-l2 * ti)) / (l2 - l1)
        r.kv(f"t_max after EOB, t_irr = {ti:g} h",
             model.t_max_residual(l1, l2, 1.0, aa1, l2 * nn2), ".2f", "h")
    r.kv("pure precursor t_max", model.t_max_daughter(l1, l2), ".2f", "h")
    r.save("companion/ch04/expected/lesson_irradiation.txt")


def main():
    lesson_atoms()
    lesson_branching()
    lesson_levels()
    lesson_reach()
    lesson_twomember()
    lesson_tmax()
    lesson_pairs()
    lesson_transient()
    lesson_ingrowth()
    lesson_principle()
    lesson_three()
    lesson_coeffs()
    lesson_matrix()
    lesson_euler()
    lesson_periodic()
    lesson_continuous()
    lesson_eluate_ratio()
    lesson_breakthrough()
    lesson_impurity()
    lesson_doses()
    lesson_life()
    lesson_irradiation()


if __name__ == "__main__":
    main()
