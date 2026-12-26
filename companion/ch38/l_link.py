"""Lesson g-link: end states for the three initiators, the effect of the
house event, and a dependence (a common supply feeding both functions)."""
import common as c
import model as m
from homayoun.report import Report

rows, psd, pd = c.end_states()
r = Report()
r.table(["initiator", "f_IE /a", "q_DHR", "f(LH) /a", "f(UT) /a"],
        [[k, v["f_ie"], v["p_dhr"], v["lh"], v["ut"]] for k, v in rows.items()],
        ["s", ".3f", ".3e", ".3e", ".3e"])
f_lh = sum(v["lh"] for v in rows.values())
f_ut = sum(v["ut"] for v in rows.values())
r.line()
r.kv("total f(LH)", f_lh, ".4e", "/a")
r.kv("total f(UT)", f_ut, ".4e", "/a")
r.kv("sum of both", f_lh + f_ut, ".4e", "/a")
for k, v in rows.items():
    r.kv(f"share of f(LH), {k}", v["lh"] / f_lh, ".3f")
r.line()
p = c.dhr_p()
mc = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP)
q_loop = m.exact_mcs(mc, p)
q_wrong = m.exact_mcs(m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_NOLOOP), p)
r.kv("q_DHR, power lost (house event true)", q_loop, ".4e")
r.kv("q_DHR, power available (house false)", q_wrong, ".4e")
r.kv("ratio", q_loop / q_wrong, ".3f")
r.line()
# dependence: one supply event feeds shutdown and heat removal
psd_c = psd
shared = 1.0e-5
r.line("a shared cause E that defeats both functions with probability 1e-5")
f = c.IE["loop_per_a"]
indep = f * psd * q_loop
dep = f * (shared + (1 - shared) * psd * q_loop)
r.kv("sequence SD fails AND DHR fails, independent", indep, ".3e", "/a")
r.kv("same, with the shared cause", dep, ".3e", "/a")
r.kv("ratio", dep / indep, ".1f")
r.save(c.out("l_link"))
