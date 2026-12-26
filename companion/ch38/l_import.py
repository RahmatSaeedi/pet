"""Lesson i-import: Birnbaum, Fussell-Vesely, RAW and RRW of the basic events
of the shutdown tree and of the heat-removal tree (power lost); FV from the
exact probability against FV from the rare-event cut-set sum."""
import common as c
import model as m
from homayoun.report import Report


def table(r, mcs, p, title):
    base, imp = m.importance(mcs, p)
    r.line(f"{title}: P(top) = {base:.4e}, {len(mcs)} minimal cut sets")
    rows = []
    for e, v in sorted(imp.items(), key=lambda kv: -kv[1]["FV"]):
        rows.append([e, v["P"], v["B"], v["FV"], m.fv_cutset(mcs, p, e), v["RAW"],
                     v["RRW"] if v["RRW"] != float("inf") else 9.99e99])
    r.table(["event", "p", "Birnbaum", "FV exact", "FV rare", "RAW", "RRW"],
            rows, ["s", ".2e", ".2e", ".4f", ".4f", ".3g", ".3g"])
    return imp


r = Report()
sdm, sdp = m.mocus(c.SD_TREE, "SD_FAIL"), c.sd_p()
table(r, sdm, sdp, "shutdown fails")
r.line()
dm, dp = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP), c.dhr_p()
table(r, dm, dp, "heat removal fails, power lost")
r.line()
# the identity B = RAW-type: P(top) = p B + P0
base, imp = m.importance(dm, dp)
e = "OPER"
p0 = base - imp[e]["B"] * dp[e]
r.kv("identity P = p B + P(p=0), event OPER: P", base, ".6e")
r.kv("  p B + P(p=0)", dp[e] * imp[e]["B"] + (base - imp[e]["FV"] * base), ".6e")
r.line()
# an event is not a component: small tree, pumps better in two senses
sp, sm = c.small_p(), m.mocus(c.SMALL_TREE, "TOP")
p_all = m.exact_mcs(sm, sp)
p_ind = m.exact_mcs(sm, {**sp, "PA": 0.0, "PB": 0.0})
p_no = m.exact_mcs(sm, {**sp, "PA": 0.0, "PB": 0.0, "CCF": 0.0})
r.kv("small tree, all events", p_all, ".3e")
r.kv("  independent pump failures zero, C kept", f"{p_ind:.3e}  ({100 * (p_ind / p_all - 1):+.1f} %)")
r.kv("  pumps never fail: C zero too", f"{p_no:.3e}  ({100 * (p_no / p_all - 1):+.1f} %)")
r.kv("heat removal, switchboard BUS: FV", imp["BUS"]["FV"], ".4f")
r.kv("heat removal, switchboard BUS: RAW", imp["BUS"]["RAW"], ".0f")
c.publish(imp_a=base, imp_b=dp[e] * imp[e]["B"] + (base - imp[e]["FV"] * base))
r.save(c.out("l_import"))
