r"""Lessons f-command, f-pairs, e-roster: who decides; which pairs need an agreement; a meeting with absent people."""
import itertools

import common as c
import model as m

if __name__ == "__main__":
    r = c.Rep()
    q = c.CM
    res = m.fsm_checks(q["states"], q["events"], q["holders"], q["table"])
    r.table(["state", "decides"] + [str(i + 1) for i in range(6)],
            [[a, b] + [str(x + 1) if x >= 0 else "-" for x in t] for a, b, t in zip(q["states"], q["holders"], q["table"])], [""] * 8)
    r.line("events: " + "; ".join(f"{i + 1} {e}" for i, e in enumerate(q["events"])))
    r.line(f"rules {len(res['defined'])} of 36, empty {len(res['undefined'])}; unreachable {res['unreachable']}, no way back {res['cannot_return']}")
    r.line("events without a rule in state: " + str({e + 1: [s + 1 for s, x in res["undefined"] if x == e] for e in range(6)}))
    r.line("the decider changes in " + str(len(res["handovers"])) + " cells")
    # three people who may decide: rule 'whoever is there' against an ordered list
    cases = list(itertools.product((0, 1), repeat=3))
    r.line(f"three people, 8 cases of presence: none {sum(sum(x) == 0 for x in cases)}, exactly one {sum(sum(x) == 1 for x in cases)}, "
           f"two or three {sum(sum(x) > 1 for x in cases)}; ordered list gives one decider in {sum(sum(x) > 0 for x in cases)}")
    r.save(c.out("l_command"))

    r = c.Rep()
    raci = c.MX["raci"]
    ag = {tuple(x) for x in c.OR["agreements"]}
    for name, rows in (("draft", raci), ("repaired", c.MX_FIXED)):
        imp = set(m.implied_pairs(rows))
        bad, _ = m.raci_check(rows)
        r.line(f"{name}: rows without exactly one A {[(i + 1, k) for i, k in bad]}; pairs needed {len(imp)}, with agreement {len(imp & ag)}")
        r.line("  without agreement: " + "; ".join(f"{c.ORG[a]}-{c.ORG[b]}" for a, b in sorted(imp - ag)))
        r.line("  agreement not needed: " + "; ".join(f"{c.ORG[a]}-{c.ORG[b]}" for a, b in sorted(ag - imp)))
        k, cost, path = m.joint_min_cover(7, imp, 4, c.JO["cost_fixed"], c.JO["cost_per_org"])
        r.line(f"  fewest rooms of four for the needed pairs {k}: {path}")
    need = set(m.implied_pairs(raci))
    P4 = [(0, 1, 2, 3), (0, 1, 5, 6), (0, 2, 4, 5), (2, 3, 4, 6)]
    in_ = [frozenset(itertools.combinations(g, 2)) & need for g in itertools.combinations(range(7), 4)]
    assert need <= {p for g in P4 for p in itertools.combinations(g, 2)}
    r.line(f"printed plan of four {P4} holds the 17 pairs; sets of three rooms that do: {sum(len(a | b | d) == len(need) for a, b, d in itertools.combinations(in_, 3))} of 6545")
    r.line("agreements per organisation: " + str(m.attendance(7, list(ag))))
    r.line("pairs n(n-1)/2: " + str({n: m.pair_count(n) for n in (2, 3, 4, 7, 8, 10, 15)}))
    r.save(c.out("l_pairs"))

    r = c.Rep()
    R = c.RO
    a, al, ql = R["a_avail"], R["a_low"], R["q_low"]
    ns, nd = [3] * 9 + [5] * 3, [1] * 9 + [2] * 3
    mean = (1 - ql) * a + ql * al
    r.line(f"12 duties: nine with one of three people, three with two of five; present {a}, in a thin week {al}, share of thin weeks {ql}")
    for x in (a, al, mean):
        r.kv(f"present {x:.3f}: one of three", m.p_role_filled(x, 3), ".4f")
        r.kv(f"present {x:.3f}: whole meeting", m.p_org_filled(x, ns, nd), ".3f")
    mix = (1 - ql) * m.p_org_filled(a, ns, nd) + ql * m.p_org_filled(al, ns, nd)
    r.kv("two kinds of week, whole meeting", mix, ".3f")
    r.kv("same mean attendance, independent", m.p_org_filled(mean, ns, nd), ".3f")
    r.kv("one person each: two kinds of week", (1 - ql) * a ** 12 + ql * al ** 12, ".3f")
    r.kv("one person each: same mean, independent", mean ** 12, ".3f")
    r.line("people per duty n (needs one), 12 duties, both ways:")
    r.table(["n", "two kinds", "independent"], [[n, (1 - ql) * m.p_role_filled(a, n) ** 12 + ql * m.p_role_filled(al, n) ** 12,
            m.p_role_filled(mean, n) ** 12] for n in (1, 2, 3, 4, 5)], ["d", ".3f", ".3f"])
    for K in (1, 12, 40):
        r.line(f"{K} duties, two kinds of week minus independent, n = 1 to 5: " + " ".join(
            f"{(1 - ql) * m.p_role_filled(a, n) ** K + ql * m.p_role_filled(al, n) ** K - m.p_role_filled(mean, n) ** K:+.3f}" for n in (1, 2, 3, 4, 5)))
    r.save(c.out("l_roster"))
