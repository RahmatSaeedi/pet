"""WE 38-2 (E): event-tree frequencies for the three initiators."""
import common as c
from homayoun.report import Report

# [start: seq]
rows, psd, pd = c.end_states()
r = Report()
r.kv("q(SD fails on demand)", psd, ".4e")
r.line()
out = []
for ie, v in rows.items():
    out.append([ie, v["f_ie"], v["p_dhr"], v["ok"], v["lh"], v["ut"]])
r.table(["IE", "f /a", "q_DHR", "f(OK)", "f(LH)", "f(UT)"], out,
        ["s", ".3f", ".3e", ".6f", ".3e", ".3e"])
f_lh = sum(v["lh"] for v in rows.values())
f_ut = sum(v["ut"] for v in rows.values())
f_ie = sum(v["f_ie"] for v in rows.values())
f_ok = sum(v["ok"] for v in rows.values())
# [end: seq]
r.line()
r.kv("sum f(IE)", f_ie, ".6f", "/a")
r.kv("f(OK)+f(LH)+f(UT)", f_ok + f_lh + f_ut, ".6f", "/a")
r.kv("f(LH)", f_lh, ".4e", "/a")
r.kv("f(UT)", f_ut, ".4e", "/a")
r.kv("f(UT)/f(LH)", f_ut / f_lh, ".1f")
r.kv("mean recurrence interval of UT", 1 / f_ut, ".3g", "a")
r.kv("mean recurrence interval of LH", 1 / f_lh, ".3g", "a")
r.save(c.out("we2"))
