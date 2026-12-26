"""Lesson sec-ch41-d-class: the graded approach as a decision function of challenge
frequency and consequence (A-803). Inputs read by key from Chapters 37-39.
Output: expected/l_d_class.txt"""
import common as c
from common import Report, m, data


def function_frequencies():
    cat = data.reg("ch37.pie_catalogue")
    out = {}
    for fn in ("RC", "HR", "CF"):
        out[fn] = sum(e["f"] for e in cat if fn in e["fn"].split(","))
    return out


def ssc_rows():
    v = c.reg("classification")
    F = function_frequencies()
    cm = v["consequence_map"]
    D = {"RC": c.hv(39, cm["RC"]), "HR": c.hv(39, cm["HR"]),
         "CF": c.hv(39, cm["CF_isolated"]) - c.hv(39, cm["CF_vented"])}
    Fcf = c.hv(38, "end_state.UT_per_a") + c.hv(38, "end_state.LH_per_a")
    rows = []
    for s in v["ssc"]:
        if s["fn"] == "none":
            f, d, sh = s["f"], s["d"], 1.0
        elif s["fn"] == "CF":
            f, d, sh = Fcf, D["CF"], s["share"]
        else:
            f, d, sh = s.get("f_override", F[s["fn"]]), D[s["fn"]], s["share"]
        e = m.risk_index(f, d, sh)
        rows.append((s["id"], s["fa"], s["fn"], f, d, sh, e, m.classify(e, v["thresholds_gy_per_a"]),
                     m.decades_to_threshold(e, v["thresholds_gy_per_a"])))
    return F, D, Fcf, rows


def main():
    F, D, Fcf, rows = ssc_rows()
    r = Report()
    r.line("safety function challenge frequency F (sum over Chapter 37 events)")
    for k, x in F.items():
        r.kv("F " + k, x, ".4f", "1/a")
    r.kv("F CF (Chapter 38 end states UT+LH)", Fcf, ".3e", "1/a")
    r.line("consequence if the function is lost (Chapter 39 doses)")
    for k, x in D.items():
        r.kv("D " + k, x, ".3e", "Gy")
    r.line()
    # [start: solve]
    r.line("id   fn    F 1/a      D Gy     share        E    class  decades")
    for i, _, fn, f, d, sh, e, cl, dec in rows:
        r.line(f"{i:<4} {fn:<5}{f:9.2e}{d:10.2e}{sh:7.4f}{e:11.2e}"
               f"  {cl:<5}{dec:+7.2f}")
    # [end: solve]
    r.line()
    for cl in ("SC-1", "SC-2", "SC-3", "NC"):
        r.kv("SSCs in " + cl, sum(1 for x in rows if x[7] == cl), "d")
    nearest = min(rows, key=lambda x: abs(x[8]) if x[6] > 0 else 99)
    r.kv("closest to a threshold: " + nearest[0], 10 ** abs(nearest[8]), ".2f", "x")
    r.save("companion/ch41/expected/l_d_class.txt")
    return F, D, Fcf, rows


if __name__ == "__main__":
    main()
