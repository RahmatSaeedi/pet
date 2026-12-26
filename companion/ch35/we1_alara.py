"""WE 35-1 (E): ALARA comparison of two shielding options (walls A and B),
with the no-wall case, the individual constraint, an alpha sweep, the
break-even alpha and the percentage statements with their bases (D-915).
Output: expected/we1_alara.txt"""
import common as c
from common import Report, m, data
import alara_opts as ao


# [start: solve]
def compare(alpha_per_sv):
    rows, _, crf = ao.options()
    a_mSv = alpha_per_sv / 1000.0
    out = {}
    for o in rows:
        out[o["name"]] = o["annual"] + a_mSv * o["S_pmSv"]
    return rows, out
# [end: solve]


def main():
    rows, alpha, crf = ao.options()
    by = {o["name"]: o for o in rows}
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    r = Report()
    r.line("individual dose against the constraint (mSv/a)")
    for o in rows:
        ok = "meets" if o["indiv_mSv"] <= cons else "exceeds"
        r.line(f"  {o['name']:5s} {o['indiv_mSv']:6.2f}  {ok} {cons:.1f}")
    r.line()
    r.line("annual total cost X + alpha S, by alpha (per person-Sv)")
    sweep = data.reg("ch35.alara_value")["sweep_per_person_Sv"]
    tab = []
    for a in sweep:
        _, tot = compare(a)
        feasible = {k: v for k, v in tot.items() if by[k]["indiv_mSv"] <= cons}
        best = min(feasible, key=feasible.get)
        tab.append([a, tot["none"], tot["A"], tot["B"], tot["C"], best])
    r.table(["alpha", "none", "A", "B", "C", "best"], tab,
            [".0e", ".0f", ".0f", ".0f", ".0f", ""])
    r.line()
    dC = by["B"]["annual"] - by["A"]["annual"]
    dS = by["A"]["S_pmSv"] - by["B"]["S_pmSv"]
    r.kv("A -> B extra annual cost", dC, ".0f")
    r.kv("A -> B collective dose averted (p-mSv/a)", dS, ".2f")
    r.kv("break-even alpha A->B (per person-Sv)", m.break_even_alpha(dC, dS) * 1000, ".0f")
    dC0 = by["A"]["annual"] - by["none"]["annual"]
    dS0 = by["none"]["S_pmSv"] - by["A"]["S_pmSv"]
    r.kv("none -> A break-even alpha (per person-Sv)", m.break_even_alpha(dC0, dS0) * 1000, ".0f")
    r.line()
    r.line("percentages with base and quantity (D-915)")
    a, b = by["A"], by["B"]
    r.kv("capital: B above A, base A", b["capital"] / a["capital"] - 1, ".4f")
    r.kv("capital: A below B, base B", a["capital"] / b["capital"] - 1, ".4f")
    r.kv("collective dose: B below A, base A", b["S_pmSv"] / a["S_pmSv"] - 1, ".4f")
    r.kv("collective dose: A above B, base B", a["S_pmSv"] / b["S_pmSv"] - 1, ".4f")
    r.kv("ratio of doses A/B", a["S_pmSv"] / b["S_pmSv"], ".2f")
    r.kv("total cost at alpha 1e5: B above A, base A",
         (compare(alpha)[1]["B"] / compare(alpha)[1]["A"]) - 1, ".4f")
    r.line()
    r.line("a late offer: wall D, transmission 0.10, capital 75000 (teaching)")
    xd = 75000.0 * crf
    sd = data.reg("ch35.shield_options")["persons"] * data.reg("ch35.shield_options")["unshielded_mSv_per_person_a"] * 0.10
    r.kv("annual cost of D", xd, ".0f")
    r.kv("collective dose with D (p-mSv/a)", sd, ".2f")
    r.kv("break-even alpha A->D (per person-Sv)", (xd - a["annual"]) / (a["S_pmSv"] - sd) * 1000, ".0f")
    r.kv("break-even alpha D->B (per person-Sv)", (b["annual"] - xd) / (sd - b["S_pmSv"]) * 1000, ".0f")
    for al in (1e5, 3e5):
        r.kv(f"total cost at alpha {al:.0e}: A, D, B", "  ".join(
            f"{x + al / 1000 * s:.0f}" for x, s in ((a["annual"], a["S_pmSv"]), (xd, sd), (b["annual"], b["S_pmSv"]))), "")
    r.kv("cheapest of A, D, B with the share 0.9 mSv/a (doses 2.4, 1.2, 0.6)", "B", "")
    r.save("companion/ch35/expected/we1_alara.txt")


if __name__ == "__main__":
    main()
