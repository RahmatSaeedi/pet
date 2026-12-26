r"""Lesson d-steel: the grid plate through the deferral grid: which nuclide dominates the sum of fractions."""
import common as c
import inventory as inv
import model as m
import plan

REFS = plan.refs()
GRID = c.A("deferral_grid")
DEC = plan.DEC


def s_of(name, t, gamma_only=False):
    conc = inv.component(name, t)
    if gamma_only:
        conc = {k: v for k, v in conc.items() if k in plan.GAMMA}
    return m.sum_of_fractions(conc, REFS)


def time_to(name, target, gamma_only=False, lo=0.0, hi=5000.0):
    """Deferral time (a) at which S falls to target, by bisection on the monotone S(t)."""
    if s_of(name, lo, gamma_only) <= target:
        return 0.0
    if s_of(name, hi, gamma_only) > target:
        return float("inf")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if s_of(name, mid, gamma_only) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson d-steel: the grid plate, Bq/g and the sum of fractions against deferral")
    r.line("reference concentrations are teaching values (A-1345), not limits")
    r.line()
    rows = []
    for t in GRID:
        x = inv.component("grid", t)
        rows.append([t] + [x[k] for k in ("Co-60", "Mn-54", "Fe-55", "Ni-63", "Ni-59")])
    r.table(["T a", "Co-60", "Mn-54", "Fe-55", "Ni-63", "Ni-59"], rows, [".0f"] + [".2e"] * 5)
    r.line()
    rows = []
    for t in GRID:
        x = inv.component("grid", t)
        parts = {k: x[k] / REFS[k] for k in x}
        s = sum(parts.values())
        dom = max(parts, key=parts.get)
        rows.append([t, s, s_of("grid", t, True), dom, parts[dom] / s])
    r.table(["T a", "S all", "S gamma", "dominant", "share"], rows, [".0f", ".3e", ".3e", "s", ".3f"])
    r.line()
    for lab, tgt in (("class D/C boundary", DEC[2]), ("class C/B boundary", DEC[1]), ("class B/A boundary", DEC[0])):
        r.kv(f"S_gamma reaches {lab} ({tgt:g})", time_to("grid", tgt, True), ".1f", "a")
    for lab, tgt in (("class D/C boundary", DEC[2]), ("class C/B boundary", DEC[1])):
        t = time_to("grid", tgt, False, hi=1.0e7)
        r.kv(f"S (all nuclides) reaches {lab}", t, ".3g", "a")
    r.line()
    # the floor: Ni-63 alone
    x0 = inv.component("grid", 0.0)
    r.kv("Ni-63 alone S at shutdown", x0["Ni-63"] / REFS["Ni-63"], ".3e")
    r.kv("Ni-63 half-lives to reach 1e4", __import__("math").log2(x0["Ni-63"] / REFS["Ni-63"] / DEC[2]), ".2f")
    r.kv("  = years", __import__("math").log2(x0["Ni-63"] / REFS["Ni-63"] / DEC[2]) * c.half_a("Ni-63"), ".0f", "a")
    r.kv("Ni-59 alone S at shutdown", x0["Ni-59"] / REFS["Ni-59"], ".3e")
    c.save(r, "l_steel")
