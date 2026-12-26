"""Lesson 13: long-lived inventory per unit of Mo-99, fixed by the fission count."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


NUCS = ("Mo-99", "Xe-133", "Ba-140", "I-131", "Sr-89", "Ce-144", "Pm-147", "Cs-137", "Sr-90")
CHAIN = {"I-131": "i131", "Xe-133": "xe133", "Pm-147": "pm147"}       # rows with a slow precursor
WAITS = (0.0, 30.0, 365.25, 5 * 365.25, 3652.5)


# [start: solve]
def activity(nuc: str, t_d: float, wait_d: float = 0.0) -> float:
    """Bq per (fission/s) of one product: irradiation t_d, then wait_d with no source.
    Three products have a slow precursor and are followed with their chain."""
    t = t_d * 86400.0
    if nuc in CHAIN:
        n = model.chain_atoms(CHAIN[nuc], 1.0, t)
        return model.lam(nuc) * float(model.chain_decay(CHAIN[nuc], n, wait_d * 86400.0)[-1])
    a = model.activity_growth(1.0, model.yield_cum(nuc), model.lam(nuc), t)
    return a * model.decay_factor(wait_d * 24.0, data.half_life(nuc, "h"))


def solve(t_d: float | None = None, wait_d: float = 0.0):
    """Rows (nuclide, half-life d, cumulative yield, activity / Mo-99 activity at
    the END of the irradiation)."""
    t_d = float(data.reg("ch27.waste_basis_days")) if t_d is None else t_d
    a_mo = activity("Mo-99", t_d)
    rows = [(n, data.half_life(n, "d"), model.yield_cum(n), activity(n, t_d, wait_d) / a_mo)
            for n in NUCS]
    return rows, a_mo
# [end: solve]


def peak(nuc: str, t_d: float):
    """(day, value) of the largest activity after the end of the irradiation."""
    return max(((activity(nuc, t_d, w / 4.0), w / 4.0) for w in range(0, 4 * 200)))[::-1]


def crossing(t_d: float) -> float:
    """Years after which Cs-137 + Sr-90 pass Ce-144 + Pm-147."""
    lo, hi = 1.0, 20.0
    for _ in range(60):
        y = 0.5 * (lo + hi)
        a = {n: activity(n, t_d, y * 365.25) for n in NUCS}
        if a["Cs-137"] + a["Sr-90"] > a["Ce-144"] + a["Pm-147"]:
            hi = y
        else:
            lo = y
    return hi


def main():
    rows, a_mo = solve()
    r = Report()
    r.line("Lesson 13: activity per Bq of Mo-99, end of a 5 d irradiation")
    r.line("(U-235 yields; I-131, Xe-133 and Pm-147 with their slow precursors)")
    r.table(["nuclide", "T1/2 d", "Y_cum", "A / A(Mo-99)"],
            [list(x) for x in rows], ["s", ".4g", ".5f", ".4g"])
    for k, lab in (("i131", "I-131"), ("xe133", "Xe-133"), ("pm147", "Pm-147")):
        r.kv(f"arrival fraction of {lab} at 5 d", model.arrival_fraction(k, 5 * 86400.0), ".4f")
    r.kv("Pm-147: largest activity at day", peak("Pm-147", 5.0)[0], ".1f")
    r.kv("Cs + Sr pass Ce + Pm after", crossing(5.0), ".2f", "a")
    r.line()
    cs = [x for x in rows if x[0] == "Cs-137"][0][3]
    sr = [x for x in rows if x[0] == "Sr-90"][0][3]
    r.kv("Cs-137 + Sr-90 per EOB curie of Mo-99", (cs + sr) * 1000.0, ".3f", "mCi")
    from l_sixday import cost
    _, a_eob, _, _, _ = cost(c.DEMAND_WEEK, 5.0, c.DELAY_H)       # Ci at EOB
    r.kv("Mo-99 at EOB, world week (5 d, 12 h)", a_eob, ".0f", "Ci")
    r.kv("world week: Cs-137 + Sr-90", (cs + sr) * a_eob, ".2f", "Ci per week")
    r.kv("world year (52 weeks)", (cs + sr) * a_eob * 52 / 1000.0, ".2f", "kCi per year")
    r.line()
    r.line("Second route: per megawatt-day of fission, and other irradiation times")
    fis_mwd = model.fission_rate(1.0e6, c.FPJ) * 86400.0
    r.kv("fissions per MWd", fis_mwd, ".4e")
    tot_ci = 0.0
    for nuc in ("Cs-137", "Sr-90"):
        n_at = fis_mwd * model.yield_cum(nuc)
        gram = n_at * float(nuc.split("-")[1]) / model.avogadro()  # mass number
        ci = n_at * model.lam(nuc) / c.CI
        tot_ci += ci
        r.kv(f"{nuc} atoms per MWd", n_at, ".4e")
        r.kv(f"{nuc} mass per MWd", gram * 1000.0, ".2f", "mg")
        r.kv(f"{nuc} activity per MWd", ci, ".3f", "Ci")
    pw = cost(c.DEMAND_WEEK, 5.0, c.DELAY_H)[3]                  # MW
    r.kv("world week: fission energy", pw * 5.0, ".2f", "MWd")
    r.kv("world week: Cs-137 + Sr-90 by this route", tot_ci * pw * 5.0, ".2f", "Ci")
    r.line()
    for t_d in (3.0, 7.0):
        rows_t, _ = solve(t_d)
        cs_t = [x for x in rows_t if x[0] == "Cs-137"][0][3]
        r.kv(f"rho(Cs-137) for T = {t_d:.0f} d", cs_t, ".4e")
    r.line()
    y_i = model.yield_cum("I-131")
    r.kv("I-131 / Mo-99 limit for T -> infinity (Y ratio)", y_i / c.Y_MO, ".4f")
    r.kv("Cs-137 / Mo-99 limit for T -> infinity (Y ratio)",
         model.yield_cum("Cs-137") / c.Y_MO, ".4f")
    r.kv("irradiation time for Cs-137 to reach half its limit",
         data.half_life("Cs-137", "a"), ".2f", "a")
    r.save("companion/ch27/expected/l_waste.txt")


if __name__ == "__main__":
    main()
