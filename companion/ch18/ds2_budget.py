"""DS-II tasks 1, 3 and 5: core states, reactivity budget, xenon in time.

Everything is read by name from the owner chapters:
  Ch 15 hand-over: the hot budget, the loss rate, the hot cycle, the rod bank
        of the Monte Carlo, the state with all rods in;
  Ch 15 lessons_b: ANL k of the three states, the three targets one by one;
  Ch 15 printed outputs: ANL's rod bank, standard errors of the Monte Carlo,
        trap change;
  Ch 14 hand-over and printed outputs: equilibrium xenon (share of the
        neutrons, worth in the core), published and Monte Carlo worths, the
        xenon added after a shutdown (three-dimensional model).
New arithmetic: the pencil checks of the studio (sums, shares, the cycle
length with two xenon worths, the hours by linear interpolation).

Writes expected/ds2_budget.txt.
"""
from __future__ import annotations

from ds2_lib import R, Report, load, read_ho, read_kv, read_row

BETA = R("hrr.beta_eff")
W = 1.5                                   # worth / share, Chapter 14's rule


def states():
    b = load(15, "lessons_b")
    ks, steps = b.ledger()
    rho = [1.0 - 1.0 / k for k in ks]
    return ks, rho, steps


# [start: budget]
def hot_budget():
    """Chapter 15 owns the budget: every size from its hand-over, by name.
    The three targets one by one are not published there; they come from
    the same function that Chapter 15 sums them with."""
    c = load(15, "lessons_b").consumers()
    cold_clean = read_ho(15, "budget.excess_cold_clean")
    cut = {n: read_ho(15, "budget.reduction." + n)
           for n in ("heating", "power", "xenon", "experiments")}
    rows = [("excess, cold clean (20 C, no Xe)", cold_clean),
            ("heat 20 -> 38 C (isothermal)", -cut["heating"]),
            ("power defect 0 -> 10 MW", -cut["power"]),
            ("equilibrium xenon (worth in core)", -cut["xenon"]),
            ("trap experiments (Te + Lu + capsule)", -cut["experiments"])]
    return dict(rows=rows, left=read_ho(15, "budget.reduction.burnup"),
                days=read_ho(15, "cycle.hot_days.anl_reference"),
                rate=read_ho(15, "cycle.reactivity_loss_per_day"),
                rho_bol=cold_clean - cut["xenon"], cold_clean=cold_clean,
                xe=cut["xenon"], te=c["te"], lu=c["lu"], cap=c["cap"])
# [end: budget]


def other_losses(h: dict) -> float:
    """Heat + power + targets, as a positive size (the part without xenon)."""
    return -(sum(v for _, v in h["rows"][1:]) + h["xe"])


def xenon() -> dict:
    """Equilibrium xenon; sizes are positive, in reactivity (not pcm)."""
    return dict(
        share=read_ho(14, "xenon.equilibrium.share_bol"),
        worth=-read_ho(14, "xenon.equilibrium.worth_in_core_bol"),
        cea=1e-5 * float(read_row(14, "l_coreworth", "CEA, start of cycle")[3]),
        eir=1e-5 * float(read_row(14, "l_coreworth", "EIR, xenon at the maximum flux")[3]),
        mc=1e-5 * float(read_row(14, "l_xemc", "equilibrium xenon")[1]),
        mc_se=1e-5 * float(read_row(14, "l_xemc", "equilibrium xenon")[2]),
        sm=-read_ho(14, "samarium.equilibrium.worth_in_core"),
        restart=1e-5 * read_kv(14, "l_hrr_cycle",
                               "core worth: excess at the restart of cycle 2"),
        clean=1e-5 * read_kv(14, "l_hrr_cycle", "core worth: excess at clean startup"),
        peak_h=read_kv(14, "l_shutdown", "peak time (root, closed form)"),
        peak_bol=-read_ho(14, "xenon.peak.extra_worth_3d_bol"),
        peak_eol=-read_ho(14, "xenon.peak.extra_worth_3d_eol"))


def added(state: str) -> list:
    """(hour, added worth in pcm) after the stop: rows of Ch 14's l_xe3d."""
    import os
    from ds2_lib import ROOT
    path = os.path.join(ROOT, "companion", "ch14", "expected", "l_xe3d.txt")
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            c = line.split()
            if len(c) == 7 and c[0] == state and "." in c[1]:
                try:
                    out.append((float(c[1]), float(c[4])))
                except ValueError:
                    pass
    if len(out) < 10:
        raise ValueError("l_xe3d table not found")
    return out


def crossing(rows: list, level: float, falling: bool) -> float:
    """Hour at which the added worth passes `level`, linear between rows."""
    pts = [(0.0, 0.0)] + rows
    for (t1, y1), (t2, y2) in zip(pts, pts[1:]):
        if (falling and y1 >= level > y2) or (not falling and y1 < level <= y2):
            return t1 + (level - y1) / (y2 - y1) * (t2 - t1)
    raise ValueError("level not crossed")


def control():
    h = hot_budget()
    # ANL's own bank worth, as Chapter 15 prints it. Its hand-over key
    # rods.four.model is the 2-D model fitted to this value (0.14467), and its
    # shutdown.all_rods_in is built on ANL's value too.
    rods = read_kv(15, "l_budget", "four rods (ANL 2D, BOL)")
    return dict(
        rods=rods, ratio=-rods / h["cold_clean"],
        sd_al=read_ho(15, "shutdown.all_rods_in"),
        sd_water=h["cold_clean"] + rods,
        mc_bank=read_ho(15, "rods.four.monte_carlo_water_trap"),
        mc_se=float(read_row(15, "l_montecarlo", "four rods, water trap")[2]),
        mc_lost=read_ho(15, "rods.share_lost_with_one_missing.monte_carlo"),
        mc_lost_se=float(read_row(15, "l_montecarlo", "share of the bank lost")[2]),
        mc_times=float(read_row(15, "l_montecarlo", "lost, in single-rod worths")[1]),
        trap_pcm=float(read_row(15, "l_montecarlo", "trap change alone, pcm")[1]),
        trap_se=float(read_row(15, "l_montecarlo", "trap change alone, pcm")[2]),
        mc_rho=float(read_row(15, "l_montecarlo", "water")[4]))


def solve() -> dict:
    ks, rho, steps = states()
    return dict(ks=ks, rho=rho, steps=steps, hot=hot_budget(), xe=xenon(),
                ctl=control())


def main():
    d = solve()
    h, x, c = d["hot"], d["xe"], d["ctl"]
    r = Report()
    r.line("DS-II tasks 1, 3, 5: core states, reactivity budget, xenon")
    r.line()
    r.line("(a) Core states, ANL keff (TECDOC-233), rods withdrawn, 20 C")
    r.table(["state", "k", "rho pcm", "rho $"],
            [[n, k, 1e5 * p, p / BETA]
             for n, k, p in zip(("fresh", "BOL", "EOL"), d["ks"], d["rho"])],
            ["s", ".5f", ".0f", ".2f"])
    r.kv("step fresh -> BOL, BOL -> EOL", f"{1e5 * d['steps'][0]:.0f}, "
         f"{1e5 * d['steps'][1]:.0f}", "", "pcm")
    r.line()
    r.line("(b) Hot reactivity budget at BOL (Ch 15)")
    r.table(["item", "pcm", "$", "share"],
            [[n, 1e5 * v, v / BETA, abs(v) / h["cold_clean"]] for n, v in h["rows"]],
            ["s", "+.0f", "+.2f", ".3f"])
    r.line("cold clean = BOL map, 20 C, no xenon, equilibrium samarium")
    r.kv("left for burnup", 1e5 * h["left"], ".0f", "pcm")
    r.kv("its share of the cold clean excess", h["left"] / h["cold_clean"], ".3f")
    r.kv("burnup loss rate", 1e5 * h["rate"], ".1f", "pcm/d")
    r.kv("hot cycle = left / rate", h["days"], ".1f", "d")
    r.kv("experiments: Te, Lu, capsule water", f"{1e5 * h['te']:+.1f}, "
         f"{1e5 * h['lu']:+.1f}, {1e5 * h['cap']:+.1f}", "", "pcm")
    loss = other_losses(h)
    r.kv("heat + power + experiments", -1e5 * loss, "+.0f", "pcm")
    r.line("xenon cancels: cold clean = rho_BOL + |rho_X|, then - |rho_X|")
    r.kv("left = rho_BOL + heat + power + exp.", 1e5 * (h["rho_bol"] - loss),
         ".0f", "pcm")
    r.kv("without heat, power, exp.: rho_BOL/rate", h["rho_bol"] / h["rate"], ".1f", "d")
    r.line()
    r.line("(c) Equilibrium xenon (positive sizes)")
    r.kv("share of the neutrons (Ch 14)", 1e5 * x["share"], ".0f", "pcm")
    r.kv("worth in the core = 1.5 x share", 1e5 * x["worth"], ".0f", "pcm")
    r.kv("  by hand", 1e5 * W * x["share"], ".0f", "pcm")
    r.kv("published: CEA; EIR at the maximum flux", f"{1e5 * x['cea']:.0f}, "
         f"{1e5 * x['eir']:.0f}", "", "pcm")
    r.kv("Monte Carlo of this book (Ch 14)", f"{1e5 * x['mc']:.0f} +- "
         f"{1e5 * x['mc_se']:.0f}", "", "pcm")
    r.kv("in dollars", x["worth"] / BETA, ".2f", "$")
    r.kv("cold clean with CEA's xenon worth", 1e5 * (h["rho_bol"] + x["cea"]), ".0f", "pcm")
    r.kv("hot cycle with it", ((h["rho_bol"] + x["cea"]) - x["cea"] - loss) / h["rate"],
         ".1f", "d")
    r.kv("samarium, worth in the core", 1e5 * x["sm"], ".0f", "pcm")
    r.kv("extra samarium at the restart", 1e5 * (x["clean"] - x["restart"]), ".0f", "pcm")
    r.line()
    r.line("(d) Xenon added after a stop from full power (Ch 14, 3-D model)")
    r.kv("time of the peak", x["peak_h"], ".1f", "h")
    r.kv("added at the peak: BOL, EOL map", f"{1e5 * x['peak_bol']:.0f}, "
         f"{1e5 * x['peak_eol']:.0f}", "", "pcm")
    for st, rho in (("BOL", d["rho"][1]), ("EOL", d["rho"][2])):
        rows = added(st)
        r.kv(f"{st}: added worth above {1e5 * rho:.0f} pcm, from, to",
             f"{crossing(rows, 1e5 * rho, False):.1f}, "
             f"{crossing(rows, 1e5 * rho, True):.1f}", "", "h")
    r.line("(all rods out, no cooling; linear interpolation between the rows)")
    r.line()
    r.line("(e) Control as physics (Ch 15; no adequacy is judged)")
    r.kv("four-rod bank worth, BOL", c["rods"], ".5f")
    r.kv("bank / cold clean excess", c["ratio"], ".2f")
    r.kv("rods in, cold clean, this core", c["sd_water"], ".5f")
    r.kv("the same, aluminium-block core (Ch 15)", c["sd_al"], ".5f")
    r.kv("bank, Monte Carlo of this book", f"{c['mc_bank']:.4f} +- {c['mc_se']:.4f}")
    r.kv("  over ANL", c["mc_bank"] / -c["rods"], ".3f")
    r.kv("one rod missing: share of the bank lost", f"{c['mc_lost']:.3f} +- "
         f"{c['mc_lost_se']:.3f}")
    r.kv("  in worths of that rod alone", c["mc_times"], ".2f")
    r.kv("trap water -> aluminium block, alone", f"{c['trap_pcm']:.0f} +- "
         f"{c['trap_se']:.0f}", "", "pcm")
    r.kv("rho of this core, Monte Carlo (Ch 15)", c["mc_rho"], ".0f", "pcm")
    r.line("(end)")
    r.save("companion/ch18/expected/ds2_budget.txt")


if __name__ == "__main__":
    main()
