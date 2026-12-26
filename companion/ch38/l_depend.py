"""Lesson g-link: two dependences that the teaching tree leaves out, each
switched on alone. Neither variant changes a hand-over value: the published
keys stay those of common.end_states().

A  second circuit: in the tree its pumps hang on the switchboard but not on
   grid and diesel. Variant A puts NOPOWER under SEC_FAIL as well.
B  loss of flow: in the tree the main pumps are not the pumps whose stop was
   the initiator. Variant B takes them away: forced flow has failed for sure.
"""
import common as c
import model as m
from homayoun.report import Report


# [start: variants]
def tree_second_circuit_needs_power():
    t = dict(c.DHR_TREE)
    t["SEC_FAIL"] = ("OR", ["NOPOWER"] + c.DHR_TREE["SEC_FAIL"][1])
    return t


def tree_flow_already_lost():
    t = dict(c.DHR_TREE)
    t["CORE_FAIL"] = ("AND", ["NATC"])
    return t
# [end: variants]


def results():
    p = c.dhr_p()
    rows, psd, pd = c.end_states()
    lh = {k: v["lh"] for k, v in rows.items()}
    base = sum(lh.values())
    mA = m.mocus(tree_second_circuit_needs_power(), "DHR_FAIL", c.HOUSE_LOOP)
    mB = m.mocus(tree_flow_already_lost(), "DHR_FAIL", c.HOUSE_NOLOOP)
    qA, qB = m.exact_mcs(mA, p), m.exact_mcs(mB, p)
    fA = base - lh["LOOP"] + c.IE["loop_per_a"] * (1 - psd) * qA
    fB = base - lh["LOF"] + c.IE["lof_per_a"] * (1 - psd) * qB
    cut = p["NOREC"] * (p["EDG_FTS"] + p["EDG_FTR"]) * p["MAKEUP"]
    return dict(base=base, q_loop=pd["LOOP"], q_no=pd["LOF"], qA=qA, qB=qB, fA=fA, fB=fB,
                newcut=cut, both=fA + fB - base, share_lof=lh["LOF"] / base, ut=sum(v["ut"] for v in rows.values()))


def main():
    v = results()
    p = c.dhr_p()
    r = Report()
    r.kv("base: q2 with power lost / power there", f"{v['q_loop']:.3e} / {v['q_no']:.3e}")
    r.kv("base: f(LH)", v["base"], ".3e", "/a")
    r.kv("share of f(LH) from loss of flow", v["share_lof"], ".2f")
    r.line()
    r.line("A: the second circuit stops too when grid and diesel are both gone")
    r.kv("new cut", f"{p['NOREC']:.3f} x {p['EDG_FTS'] + p['EDG_FTR']:.4f} x {p['MAKEUP']:.5f} = {v['newcut']:.2e}")
    r.kv("q2, power lost", v["qA"], ".3e")
    r.kv("  over the base", v["qA"] / v["q_loop"], ".1f")
    r.kv("f(LH)", v["fA"], ".3e", "/a")
    r.kv("  over the base", v["fA"] / v["base"], ".1f")
    r.line()
    r.line("B: after loss of flow the main pumps are the ones that stopped")
    r.kv("q2, loss of flow", v["qB"], ".3e")
    r.kv("  over the base", v["qB"] / v["q_no"], ".1f")
    r.kv("f(LH)", v["fB"], ".3e", "/a")
    r.kv("  over the base", v["fB"] / v["base"], ".1f")
    r.line()
    r.kv("A and B together: f(LH)", v["both"], ".3e", "/a")
    r.kv("f(UT), unchanged", v["ut"], ".3e", "/a")
    r.save(c.out("l_depend"))


if __name__ == "__main__":
    main()
