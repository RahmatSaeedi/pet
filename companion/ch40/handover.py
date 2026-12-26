"""Chapter 40 hand-over: {value, unit, note, tag, source, retrieved}. Every key
is tag m; the note names the tag of each input. Counts are SNAPSHOTS of the
book's own files (they grow); a consumer must read the date in `retrieved`.
Key names are those of the first draft: Chapters 62 and 70 read them.
Writes expected/handover.json, handover.txt, chapters/40/_40-gen-handover.qmd."""
import json
import os
import common as c
from common import Report, ROOT, RETRIEVED, m
import ledger as L
import we1_sarmap as w1
import we3_ledger as w3

JSON = os.path.join(ROOT, "companion", "ch40", "expected", "handover.json")
NL = chr(10)
UNIT = {"": "بی‌یکا", "a": "سال"}
FA = {
    "ledger.register.entries": "ورودی‌های نشان‌دار در ثبت همه فصل‌ها",
    "ledger.register.tag_c_share": "سهم فرض آموزشی از آن‌ها، همه فصل‌ها",
    "ledger.register.tag_c_share_parts_1_to_6": "همان سهم، فقط در شش بخش اول",
    "ledger.A.distinct_ids": "فرض‌های شماره‌دار",
    "ledger.U.declared": "پرسش‌های باز اعلام‌شده",
    "ledger.U.reader_unclassified_share": "سهم پرسش‌هایی که برنامه راه بستنشان را نفهمید",
    "ledger.U.route.unread_document": "پرسش‌هایی که سندی نخوانده می‌خواهند",
    "ledger.U.route.value_unverified": "پرسش‌هایی که مقداری تأییدنشده دارند",
    "standards.register.rows": "سطرهای فهرست استانداردهای کتاب",
    "standards.register.reopen_before_print": "سطرهایی که پیش از چاپ باید دوباره باز شوند",
    "sar.map.verified_feeder_share": "سهم پیوندهای طرح قدیمی گزارش که فصل کتابشان در فهرست کتاب راستی‌آزمایی شده است",
    "evidence.chain.erosion.reference_case.product": "دوازده برگ $0.95$، مستقل",
    "evidence.chain.erosion.reference_case.bonferroni": "همان، با هر وابستگی: مرز پایین",
    "graded.rigor.ratio_H1000_to_H10": "نسبت کوشش بهینه، زیان مورد انتظار $1000$ به $10$",
    "psr.interval.reference_case.T_star": "کم‌هزینه‌ترین فاصله بازنگری در مدل آموزشی",
    "defence.common_cause.ratio_beta_0p1_to_independent": "سه سطح با علت مشترک، نسبت به استقلال",
    "review.questions.total_over_first_round": "همه پرسش‌ها نسبت به دور اول",
}


# [start: build]
def build():
    out = {}

    def put(key, value, unit, note, source):
        assert note and source
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m",
                    "source": source, "retrieved": RETRIEVED}

    ents, by = L.a_stats()
    tab, ub = L.u_stats()
    src = "Chapter 40 programs reading data/register.d/*.yml (inputs tag b or c as entered)"
    put("ledger.register.entries", len(ents), "entries",
        f"register entries with a tag, all chapters, snapshot {RETRIEVED}", src)
    put("ledger.register.tag_c_share", sum(1 for e in ents if e["tag"] == "c") / len(ents), "",
        "share of register entries tagged c (teaching assumption), same snapshot", src)
    six = [n for k, n in by.items() if k in L.PARTS]
    put("ledger.register.tag_c_share_parts_1_to_6", sum(n["c"] for n in six) / sum(sum(n.values()) for n in six), "",
        "the same share for Chapters 1 to 40 only (the later chapters are first drafts), same snapshot", src)
    put("ledger.A.distinct_ids", len(c.ledger_a_ids()), "ids",
        "distinct A-ids found in ledger fields of the register overlays", src)
    usrc = "Chapter 40 programs reading chapter u-files, overlays and the project ledger"
    put("ledger.U.declared", len(tab), "ids",
        "distinct U-ids declared in the ledger texts; description snippets only", usrc)
    cnt = {k: sum(1 for v in tab.values() if v[0] == k) for k in "RVJGMDCX"}
    rd, ag = w3.hand_check(tab)
    put("ledger.U.reader_unclassified_share", cnt["X"] / len(tab), "",
        "share of declared U-ids the keyword reader could not route; the reader agrees with a "
        f"human in {len(ag)} of {len(rd)} readable sample ids (see checks.json)", usrc)
    put("ledger.U.route.unread_document", cnt["R"], "ids",
        "ids routed R (a document was not read) by the keyword reader", usrc)
    put("ledger.U.route.value_unverified", cnt["V"], "ids",
        "ids routed V (a value unverified) by the keyword reader", usrc)
    rows = c.register_rows()
    reopen = sum(1 for x in rows if (("Y(s)" in x["verified"] or "Partial" in x["verified"]) or x["verified"].replace("*", "").startswith("UNVERIFIED")))
    put("standards.register.rows", len(rows), "rows",
        "rows of research/source-register.md Part A tables; verification levels read as written there",
        "research/source-register.md (rows carry their own Y, Y(s), Partial levels)")
    put("standards.register.reopen_before_print", reopen, "rows",
        "rows whose verification level is Y(s), Partial or UNVERIFIED: to be re-opened before print",
        "research/source-register.md")
    sm, _, _ = w1.analyse()
    put("sar.map.verified_feeder_share", sum(len(s["verified"]) for s in sm) /
        sum(len(s["feeders"]) for s in sm), "",
        "share of (SAR chapter, book chapter) links whose book chapter has status verified in "
        "the book chapter list; the SAR outline is the book's own teaching outline (A-786, tag c)",
        "the book chapter list and register group ch40")
    ch = c.reg("chain_links")
    ps = [ch["reference_p"]] * ch["reference_n"]
    base = (f"{ch['reference_n']} independent links, each confidence {ch['reference_p']} "
            "(A-783, tag c; a teaching value, not a claim about any real link)")
    put("evidence.chain.erosion.reference_case.product", m.chain_product(ps), "", base, "Chapter 40 model")
    put("evidence.chain.erosion.reference_case.bonferroni", m.chain_bonferroni(ps), "",
        base + "; lower bound valid for any dependence", "Chapter 40 model")
    g = c.reg("graded")
    put("graded.rigor.ratio_H1000_to_H10", m.rigor_optimum(1000, g["k_per_unit"], g["cost_per_unit"]) /
        m.rigor_optimum(10, g["k_per_unit"], g["cost_per_unit"]), "",
        f"d*(H)=ln(kH/c)/k with k={g['k_per_unit']}, c={g['cost_per_unit']} (A-784, tag c)",
        "Chapter 40 model")
    p = c.reg("psr")
    put("psr.interval.reference_case.T_star", m.psr_optimum(p["review_cost"], p["cost_per_change_year"],
                                                            p["changes_per_year"]), "a",
        f"sqrt(2R/(a lam)) with R={p['review_cost']}, a={p['cost_per_change_year']}, "
        f"lam={p['changes_per_year']} (A-793, tag c); not a regulatory interval", "Chapter 40 model")
    d = c.reg("defence")
    put("defence.common_cause.ratio_beta_0p1_to_independent",
        m.levels_fail_beta(d["q"], d["n_levels"], 0.10) / m.levels_fail_independent(d["q"], d["n_levels"]),
        "", f"q={d['q']}, n={d['n_levels']} levels, beta=0.10 (A-785, tag c)", "Chapter 40 model")
    rv = c.reg("review")
    put("review.questions.total_over_first_round",
        m.review_total(rv["first_round_questions"], rv["residual_fraction"]) / rv["first_round_questions"],
        "", f"1/(1-rho) with rho={rv['residual_fraction']} (A-789, tag c)", "Chapter 40 model")
    return out
# [end: build]


def main():
    out = build()
    with open(JSON, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("hand-over keys of Chapter 40 (all tag m; snapshot " + RETRIEVED + ")")
    r.line()
    for k, v in out.items():
        r.line(f"{k[:52]:<52}{v['value']:>14.6g}")
    r.save("companion/ch40/expected/handover.txt")
    zw = "\u200b"
    rows = []
    for k, v in out.items():
        name = k.replace(".", "." + zw).replace("_", "_" + zw)
        rows.append(f"| {FA[k]} | ${v['value']:.4g}$ | {UNIT.get(v['unit'], 'تعداد')} | [{name}]{{.ltr}} |")
    head = ["| چه عددی | مقدار | یکا | نام کلید |", "|:------|--:|:--|:-------|"]
    txt = ("<!-- GENERATED by companion/ch40/handover.py; do not edit. -->" + NL + NL + NL.join(head + rows)
           + NL + NL + ": عددهایی که این فصل به فصل‌های بعد می‌دهد. شمارش‌ها از یک روزند و هر بار تازه می‌شوند "
           + "{#tbl-ch40-handover}" + NL)
    with open(os.path.join(ROOT, "chapters", "40", "_40-gen-handover.qmd"), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
