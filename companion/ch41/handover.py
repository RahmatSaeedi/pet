"""Chapter 41 hand-over (D-929/D-936 schema {value, unit, note, tag, source, retrieved}).
Tag m for every key this book computes (the note names each input's own tag); one tag-b key
for the secondary-summary estimate table. Counts read from the book's own files are
SNAPSHOTS of the day in `retrieved`. Writes expected/handover.json, handover.txt and
chapters/41/_41-gen-handover.qmd."""
import json
import os
import common as c
from common import Report, ROOT, RETRIEVED, m, data
import l_c_phases
import l_c_inputs
import l_c_basis
import l_d_class
import l_e_vmodel
import we1_decomp as w1

JSON = os.path.join(ROOT, "companion", "ch41", "expected", "handover.json")
NL = chr(10)
NOT_PRINTED = ("trace.", "inputs.drain_time.")     # counts of the book and the pool drain: in the JSON only


# [start: build]
def build():
    out = {}

    def put(key, value, unit, note, source, tag="m"):
        assert note and source and tag in ("a", "b", "c", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    src = "Chapter 41 programs (companion/ch41)"
    ph = c.reg("phases")
    parts, tot = m.phase_rework(ph["closed_share"], ph["knowledge"], ph["fan_out"])
    put("phases.rework.items_per_decision", tot, "items",
        f"sum of closed_p (1-known_p) fan_p over {len(ph['closed_share'])} phases; closed shares {ph['closed_share']}, "
        f"known {ph['knowledge']}, fan-out {ph['fan_out']} (A-800, all tag c)", src)
    put("phases.wrong_share", m.wrong_share(ph["closed_share"], ph["knowledge"]), "",
        "share of decisions closed before the facts are known (A-800, tag c)", src)
    sens, gp, gf = l_c_inputs.main()
    put("inputs.drain_time.rel_sigma_as_published", gp ** 0.5, "",
        "first-order relative sigma of the Chapter 37 pool drain time with every input at the "
        "tag-c relative uncertainty (A-801 tag c); the inputs come from Chapter 37 and 22 (tag c)", src)
    put("inputs.drain_time.rel_sigma_after_firming", gf ** 0.5, "",
        "same, with area, depth and core-top height at tag-a and the discharge coefficient at tag-b "
        "relative uncertainty (A-801, tag c values); the opening diameter stays tag c", src)
    count, ut, lh, pk, s1, s2 = l_c_basis.main()
    put("basis.ria.peak_power_log_slope_25_to_100ms", s2, "",
        "d ln(peak power)/d ln(shutdown delay) between the Chapter 37 delay cases 0.025 s and 0.100 s "
        "(Chapter 37 keys, tag m)", src)
    F, D, Fcf, rows = l_d_class.main()
    cl = {}
    for x in rows:
        cl[x[7]] = cl.get(x[7], 0) + 1
    for k in ("SC-1", "SC-2", "SC-3", "NC"):
        put(f"class.ssc.count.{k}", cl.get(k, 0), "SSCs",
            "count of the 13 generic SSCs of A-803 in this class under the teaching thresholds "
            f"{c.reg('classification')['thresholds_gy_per_a']} Gy/a (tag c); consequences and frequencies read from Chapters 37-39 (tag m)", src)
    s4 = [x for x in rows if x[0] == "s4"][0]
    put("class.ssc.s4.index_Gy_per_a", s4[6], "Gy/a",
        "E = F D share for the decay-heat flap valves: F summed over Chapter 37 events challenging HR, "
        "D = Chapter 39 dose.RC1.vented thyroid (tag m), share 1.0 (A-803, tag c)", src)
    v = c.reg("seismic")
    for b in (0.4,):
        put("seismic.pf_over_hazard.beta_0p4", m.pf_closed(1.0, b, v["H0_per_a"], v["a0_g"], v["slope_p"]) /
            m.hazard(1.0, v["H0_per_a"], v["a0_g"], v["slope_p"]), "",
            f"exp(p^2 beta^2/2) with p = {v['slope_p']}, beta = {b} (A-804, tag c)", src)
        ad = m.level_for(v["design_exceedance_per_a"], v["H0_per_a"], v["a0_g"], v["slope_p"])
        put("seismic.capacity_over_design.beta_0p4", m.capacity_for(v["target_failure_per_a"], b, v["H0_per_a"],
            v["a0_g"], v["slope_p"]) / ad, "",
            f"median capacity for failure frequency {v['target_failure_per_a']:.0e}/a over the level of exceedance "
            f"{v['design_exceedance_per_a']:.0e}/a, invented hazard curve (A-804, tag c)", src)
    vm = c.reg("vmodel")
    esc, _ = m.v_escape(vm["inject_share"], vm["e_diag"], vm["e_off"], [3, 2, 1, 0])
    put("vmodel.escape.total", sum(esc), "",
        f"injected shares {vm['inject_share']}, matched detection {vm['e_diag']}, mismatched {vm['e_off']} (A-806, tag c)", src)
    mg = c.reg("margin_stack")
    put("margin.stack.arith_over_rss", m.stack_arith(mg["n_factors"], mg["sigma_each"]) /
        m.stack_rss(mg["n_factors"], mg["sigma_each"]), "",
        f"{mg['n_factors']} log-normal factors, sigma {mg['sigma_each']} each, 95 % value (A-808, tag c)", src)
    s = c.snap()
    t = s["trace"]
    tag = f"book files read {RETRIEVED}; coverage items of chapters 1-40 against section labels on disk"
    put("trace.items.chapters_1_to_40", t["items_total_1_to_40"], "items", tag + " (a snapshot)", "outline/coverage.yml read by companion/ch41/snapshot.py")
    put("trace.lessons.orphan_share", t["lessons_uncited"] / t["lessons"], "",
        tag + f"; lesson-level sections cited by no item: {t['lessons_uncited']} of {t['lessons']} (a snapshot; orphan defined in A-815)",
        "outline/coverage.yml and chapters/*/_*.qmd read by companion/ch41/snapshot.py")
    h = s["handover"]
    put("trace.handover.read_share", h["keys_read_by_another_chapter"] / h["leaf_keys"], "",
        f"leaf keys read by name by another chapter over leaf keys published, {h['leaf_keys']} keys, {h['producer_chapters']} producers (a snapshot)",
        "companion/ch*/expected/*.json and companion/ch*/*.py read by companion/ch41/snapshot.py")
    lam, sc, slot, f, nb, per_day, per_batch = w1.chain()
    import math
    t_first = f["transfer_min"] + f["qc_min"] + f["dispatch_min"] + f["onsite_transfer_min"]
    gains = f["transfer_eff"] * f["synthesis_yield_ndc"] * f["qc_eff"] * f["syringe_eff"] * math.exp(-lam * t_first)
    n = int(math.ceil(per_batch))
    need = sum(f["admin_activity_MBq"] * math.exp(lam * (k // sc) * slot) for k in range(n))
    put("we1.eob_activity_per_day_GBq", nb * need / gains / 1000.0, "GBq",
        f"{per_day} patients per day, {nb} batches per day, administered {f['admin_activity_MBq']} MBq (tag c, A-008), "
        f"retained fraction {gains:.4f}; fdg inputs tag c, F-18 half-life tag a", src)
    ec = c.reg("estimate_class")
    i2 = ec["classes"].index(2)
    put("estimate.class2.range_width_pct", ec["high_pct"][i2] - ec["low_pct"][i2], "%",
        # D-936: this is the book's own subtraction, not a number the source prints,
        # so it is tag m and its note names the tag of each input.
        "width of the indicative accuracy range of estimate class 2, COMPUTED by this book as "
        "+" + format(ec["high_pct"][i2], ".0f") + " - (" + format(ec["low_pct"][i2], ".0f") + ") = "
        + format(ec["high_pct"][i2] - ec["low_pct"][i2], ".0f") + " %; the end points are the outer ends of the class-2 range "
        "printed in DOE G 413.3-21A (2018), Table 4-2 (tag b), which follows AACE RP 18R-97 (itself not read); "
        "the WIDTH is printed by no source",
        "computed from the class-2 end points of DOE G 413.3-21A, Table 4-2 (read 2026-12-24)",
        tag="m")
    return out
# [end: build]


def main():
    out = build()
    with open(JSON, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("hand-over keys of Chapter 41 (every key is tag m: computed by this book)")
    r.line()
    for k, v in out.items():
        r.line(f"{k[:52]:<52}{v['value']:>14.6g}")
    r.save("companion/ch41/expected/handover.txt")
    txt = ("<!-- GENERATED by companion/ch41/handover.py; do not edit. -->" + NL * 2
           + "| کلید | مقدار | یکا | برچسب |" + NL + "|--------------------------|----------|-------|----|" + NL)
    for k, v in sorted(out.items()):
        if k.startswith(NOT_PRINTED):
            continue
        x = format(v["value"], ".4g")
        if "e" in x:
            a, b = x.split("e")
            x = a + chr(92) + "times10^{" + str(int(b)) + "}"
        txt += f"| [{k}]{{.ltr}} | ${x}$ | [{v['unit'] or '1'}]{{.ltr}} | (م) |" + NL
    txt += (NL + ": کلیدهای فصل ۴۱. همه محاسبه‌شده‌اند؛ یادداشت هر کلید در فایل [handover.json]{.ltr} برچسب ورودی‌هایش را می‌گوید. "
            "چند کلید که درسی در این فصل ندارند فقط در همان فایل آمده‌اند. هیچ‌کدام مقدار طراحی نیست {#tbl-ch41-handover}" + NL)
    with open(os.path.join(ROOT, "chapters", "41", "_41-gen-handover.qmd"), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
