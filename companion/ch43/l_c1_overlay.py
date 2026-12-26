"""Lesson sec-ch43-c-overlay: three zonings laid over one site, and the audit
that finds rooms and neighbours whose labels cannot live together (A-844, A-855).
Output: expected/l_c1_overlay.txt"""
import itertools
import common as c
from common import Report, m


def rules_ok(rad, grade, acc):
    if rad == "public" and grade != "none":
        return False                          # r1
    if grade in ("B", "A") and acc < 2:
        return False                          # r2
    if acc == 3 and rad != "controlled":
        return False                          # r3
    return True


def adjacency_violations(perm):
    """Neighbouring slots (grid steps) whose access levels differ by > 1."""
    za = c.m.reg("zone_attributes")["access_level"]
    codes = c.m.reg("units")["codes"]
    step = c.m.reg("tuple_rules")["max_adjacent_access_step"]
    at = {perm[u]: codes[u] for u in range(9)}
    bad = []
    for s in range(9):
        for t in (s + 1, s + 3):
            if (t == s + 1 and s % 3 == 2) or t > 8:
                continue
            a, b = at[s], at[t]
            if abs(za[a] - za[b]) > step:
                bad.append((a, b))
    return bad


def main():
    z = c.m.reg("zone_attributes")
    r = Report()
    r.line("zone labels per unit (teaching assignment, A-844)")
    # [start: solve]
    rads = ["controlled", "supervised", "public"]
    grades = ["none", "D", "C", "B", "A"]
    tuples = list(itertools.product(rads, grades, range(4)))
    ok = [t for t in tuples if rules_ok(*t)]
    rows = []
    for u in c.m.reg("units")["codes"]:
        t = (z["rad_class"][u], z["gmp_grade"][u], z["access_level"][u])
        verdict = "ok" if rules_ok(*t) else "VIOLATES"
        rows.append([u, t[0], t[1], t[2], verdict])
    # [end: solve]
    r.table(["unit", "radiological", "GMP", "access", "rules"], rows,
            ["", "", "", "d", ""])
    r.line()
    r.kv("all label triples", len(tuples), "d")
    r.kv("triples passing r1-r3", len(ok), "d")
    r.kv("share passing", len(ok) / len(tuples), ".3f")
    r.line()
    A = m.perm_from_grid([list("RCP"), list("FTW"), list("LMA")])
    B = m.perm_from_grid([list("ATF"), list("RPC"), list("WML")])
    best = m.perm_from_grid([list("MAT"), list("RPF"), list("WLC")])
    r.line("neighbour pairs whose access levels differ by more than 1")
    for name, p in (("A construction order", A), ("B hand zoning", B), ("C cost optimum", best)):
        bad = adjacency_violations(p)
        r.kv(name, len(bad), "d", " ".join(a + b for a, b in bad))
    r.save(c.OUT + "l_c1_overlay.txt")


if __name__ == "__main__":
    main()
