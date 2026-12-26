"""Lesson sec-ch35-f-discrete: discrete options, total cost, incremental
cost per person-mSv averted. Output: expected/l_f_discrete.txt"""
import common as c
from common import Report, m, data
import alara_opts as ao


def main():
    rows, alpha, crf = ao.options()
    a_mSv = alpha / 1000.0                  # currency per person-mSv
    r = Report()
    r.kv("alpha (per person-Sv)", alpha, ".0f")
    r.kv("alpha (per person-mSv)", a_mSv, ".1f")
    r.kv("CRF", crf, ".5f")
    r.line()
    # [start: solve]
    tab = []
    for o in rows:
        tab.append([o["name"], o["B"], o["annual"], o["S_pmSv"],
                    o["annual"] + a_mSv * o["S_pmSv"]])
    r.table(["option", "B", "annual X", "S (p-mSv)", "X + alpha S"], tab,
            ["", ".2f", ".0f", ".2f", ".0f"])
    best = min(tab, key=lambda t: t[4])
    r.kv("lowest total", best[0], "")
    r.line()
    r.line("incremental step (next better wall)")
    inc = []
    for a, b in zip(rows[:-1], rows[1:]):
        dC = b["annual"] - a["annual"]
        dS = a["S_pmSv"] - b["S_pmSv"]
        step = a["name"] + "->" + b["name"]
        inc.append([step, dC, dS, dC / dS, dC / dS * 1000.0])
    # [end: solve]
    r.table(["step", "dC", "dS (p-mSv)", "per p-mSv", "per p-Sv"], inc,
            ["", ".0f", ".2f", ".1f", ".0f"])
    r.line()
    b = data.reg("ch35.constraint_budget")
    for cons in (b["worker_constraint_mSv_per_a"], b["worker_constraint_mSv_per_a"] * b["shares"]["pet_uptake_scanner"]):
        ok = [t for t, o in zip(tab, rows) if o["indiv_mSv"] <= cons + 1e-9]
        r.kv(f"constraint {cons:.1f} mSv/a: meeting it, cheapest", " ".join(t[0] for t in ok) + "  ->  " + min(ok, key=lambda t: t[4])[0], "")
    r.save("companion/ch35/expected/l_f_discrete.txt")


if __name__ == "__main__":
    main()
