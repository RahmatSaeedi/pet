"""WE 3-6 (A): Q-value, threshold and entrance Coulomb barrier of every
production reaction of the Homayoun product list (AME2020 masses).

Outputs: expected/we6_qtable.txt, chapters/03/_03-gen-qtable.qmd,
diagrams/data/ch03-qvalues.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, write_csv, PRODUCTION, ltr, \
    nuc_md, reaction_md, write_qmd

R0 = data.reg("nuclear_models.r0_charge_fm")
ROUTE_FA = {"cyclotron": "سیکلوترون", "reactor": "رآکتور",
            "history": "تاریخی"}


# [start: solve]
def row(product: str, route: str, rx: model.Reaction) -> list:
    """Q, its 1-sigma, exact threshold and the entrance barrier (lab)."""
    q = rx.q()
    th = model.reaction_threshold(rx)
    z1, a1 = model.za(rx.projectile)
    z2, a2 = model.za(rx.target)
    v_lab = 0.0
    if z1 > 0:
        v = model.coulomb_barrier(z1, a1, z2, a2, R0)
        v_lab = model.barrier_lab(v, model.mass_mev(rx.projectile),
                                  model.mass_mev(rx.target))
    return [product, route, rx, q, rx.q_unc() * 1000, th, v_lab]
# [end: solve]


def main() -> None:
    rows = [row(p, k, rx) for p, k, rx in PRODUCTION]
    r = Report()
    r.line(f"Production reactions: Q, threshold and barrier (r0 = {R0} fm)")
    r.line()
    r.table(["reaction", "route", "Q MeV", "sQ keV", "T_th MeV",
             "V_C lab"],
            [[x[2].label(), x[1], x[3], x[4], x[5], x[6]] for x in rows],
            ["s", "s", "+.4f", ".2f", ".3f", ".2f"])
    r.line()
    endo = [x for x in rows if x[3] < 0]
    exo = [x for x in rows if x[3] >= 0]
    r.kv("endoergic reactions", len(endo), "d")
    r.kv("exoergic reactions", len(exo), "d")
    hi = max(rows, key=lambda x: x[4])
    r.kv("largest sigma(Q)", f"{hi[4]:.2f} keV ({hi[2].label()})")
    cyc = [x for x in rows if x[1] == "cyclotron"]
    above = [x[2].label() for x in cyc if x[6] > x[5]]
    r.kv("cyclotron reactions with V_C > T_th", len(above), "d")
    beam = data.reg("cyclotron.energy")
    out = [x[2].label() for x in cyc if x[5] > beam]
    r.kv(f"thresholds above the {beam} MeV beam", ", ".join(out) or "none")
    r.save("companion/ch03/expected/we6_qtable.txt")

    lines = ["| محصول | دستگاه | واکنش | $Q$ ([MeV]{.ltr}) "
             "| $\\sigma_Q$ ([keV]{.ltr}) | $T_\\mathrm{th}$ ([MeV]{.ltr}) "
             "| $V_\\mathrm{C}$ آزمایشگاه ([MeV]{.ltr}) |",
             "|---|---|------|---|---|---|---|"]
    for p, k, rx, q, dq, th, vl in rows:
        lines.append(f"| {nuc_md(p)} | {ROUTE_FA[k]} | {reaction_md(rx)} | "
                     f"{ltr(f'{q:+.3f}')} | {ltr(f'{dq:.2f}')} | "
                     f"{ltr(f'{th:.3f}')} | "
                     f"{ltr(f'{vl:.2f}') if vl else '—'} |")
    cap = (": مقدار $Q$، انرژی آستانه نسبیتی و بلندی سد کولنی در کانال ورود (در "
           "دستگاه آزمایشگاه، $r_0=1.2\\ \\mathrm{fm}$) برای واکنش‌های تولید "
           "فهرست محصولات پردیس همایون. جرم‌ها از [AME2020]{.ltr}. نتیجه "
           "آموزشی — مقدار طراحی نیست. {#tbl-ch03-qtable}")
    write_qmd("qtable", "\n".join(lines) + "\n\n" + cap)
    nan = float("nan")
    write_csv("diagrams/data/ch03-qvalues.csv", ["k", "cyc", "rea", "his"],
              [[i + 1] + [x[3] if x[1] == k else nan
                          for k in ("cyclotron", "reactor", "history")]
               for i, x in enumerate(rows)])


if __name__ == "__main__":
    main()
