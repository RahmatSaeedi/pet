"""Lesson sec-ch36-g-margin: a margin is a ratio of a calculated quantity to
a threshold, and only its criterion, its uncertainty and its owner make it
mean anything. Reads Chapter 21's ratios by name. The three criteria are
teaching values (register A-706), NOT published criteria.
Output: expected/l_g_margin.txt"""
import common as c
from common import Report, data, m


# [start: solve]
def margins():
    v = {k: c.hv(21, k) for k in
         ("onb_power_ratio", "ofi_power_ratio", "chfr_mirshak",
          "chfr_sudo_kaminaga")}
    anl_on, anl_dnb = c.text_number(
        21, "l_margins.txt", "ONB margin, DNB margin (Mirshak) ..", 0), \
        c.text_number(21, "l_margins.txt",
                      "ONB margin, DNB margin (Mirshak) ..", 1)
    mod_on = c.text_number(21, "l_margins.txt",
                           "this model, ANL factors: ONB ratio ..")
    mod_dnb = c.text_number(21, "l_margins.txt",
                            "this model, ANL factors: CHF Mirshak ..")
    err_m = float(data.reg("ch21_corr.mirshak_range")["fit_error"])
    err_s = float(data.reg("ch21_corr.sudo_kaminaga_range")["min_error"])
    return v, (anl_on, anl_dnb), (mod_on, mod_dnb), err_m, err_s
# [end: solve]


def main():
    v, anl, mod, em, es = margins()
    r = Report()
    for k, x in v.items():
        r.kv(k + " (Ch 21)", x, ".3f")
    r.line()
    r.line("model against the published ANL margins, ANL factors (base: ANL)")
    r.kv("ONB ratio: model, ANL", f"{mod[0]:.3f}, {anl[0]:.2f}")
    r.kv("model below ANL by", 100 * (1 - mod[0] / anl[0]), ".1f", "%")
    r.kv("CHF (Mirshak): model, ANL", f"{mod[1]:.3f}, {anl[1]:.2f}")
    r.kv("model below ANL by", 100 * (1 - mod[1] / anl[1]), ".1f", "%")
    r.line()
    r.line("margin over a criterion: ratio / criterion, teaching criteria")
    crit = c.a36("margin_criteria")["teaching_criteria"]
    rows = []
    for name in ("onb_power_ratio", "chfr_sudo_kaminaga", "chfr_mirshak"):
        rows.append([name] + [v[name] / q for q in crit])
    r.table(["ratio"] + [f"/{q:.1f}" for q in crit], rows,
            ["s"] + [".2f"] * len(crit))
    r.line()
    r.line("the same ratios moved by the correlation's own error")
    ms, ss = v["chfr_mirshak"] * (1 - em), v["chfr_sudo_kaminaga"] * (1 + es)
    r.kv(f"Mirshak {v['chfr_mirshak']:.3f} x (1 - {em:.2f})", ms, ".2f")
    r.kv(f"Sudo-Kaminaga {v['chfr_sudo_kaminaga']:.3f} x (1 - {abs(es):.2f})", ss,
         ".2f")
    r.kv("lowest of the two over the ONB ratio", min(ms, ss) / v["onb_power_ratio"], ".3f")
    r.save(c.out("l_g_margin"))


if __name__ == "__main__":
    main()
