"""Lesson sec-ch43-f-conflict: count flow crossings. Each OD pair is routed on
the corridor grid; N_x sums K over edges shared by two conflicting flows.
Compared: greedy in the fixed order of A-841 and the best of all 720 routing
orders (a different procedure). Output: expected/l_f1_crossings.txt"""
import common as c
import fullcount
from common import Report, m

LAYS = {"A construction order": ["RCP", "FTW", "LMA"],
        "B hand zoning": ["ATF", "RPC", "WML"],
        "C cost optimum": ["MAT", "RPF", "WLC"],
        "D zoned optimum": ["CAT", "RPF", "WML"]}


def main():
    r = Report()
    rows = []
    for name, lay in LAYS.items():
        p = c.m.perm_from_grid([list(x) for x in lay])
        # [start: solve]
        use = c.m.route_all(p)
        nx, ex = c.m.crossing_counts(use)
        (best, order), (worst, _), n = c.m.best_routing(p)
        # [end: solve]
        lo, hi = fullcount.route_range(p, starts=2000)
        rows.append([name[:1], c.m.travel_cost(p), nx, ex, best[0], worst[0], lo, hi])
    r.table(["arrangement", "J", "Nx", "Ex", "Nx best",
             "Nx worst", "low found", "high found"], rows, ["", ".1f", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f"])
    r.line("(best/worst: 720 orders of choice; low/high found: local search over all shortest routes, 2000 starts)")
    r.line()
    p = c.m.perm_from_grid([list("MAT"), list("RPF"), list("WLC")])
    use = c.m.route_all(p)
    K, ko = c.m.conflict_K()
    kidx = {f: k for k, f in enumerate(ko)}
    r.line("shared corridor segments in C (greedy):")
    import itertools
    edges = set()
    for f in c.m.FLOWS:
        edges |= set(use[f])
    for e in sorted(edges):
        fs = [f for f in c.m.FLOWS if e in use[f]]
        score = sum(K[kidx[a], kidx[b]] for a, b in itertools.combinations(fs, 2))
        if score >= 3:
            r.line(f"  {e[0]}-{e[1]}  score {score:.0f}  " + ",".join(fs))
    r.line()
    r.line("which flow pairs make up Nx of C (greedy): sum of K over shared edges")
    pair = {}
    for e in edges:
        fs = [f for f in c.m.FLOWS if e in use[f]]
        for a, b in itertools.combinations(fs, 2):
            pair[(a, b)] = pair.get((a, b), 0.0) + K[kidx[a], kidx[b]]
    for (a, b), v in sorted(pair.items(), key=lambda t: -t[1])[:6]:
        r.line(f"  {a:11s} x {b:11s} {v:4.0f}")
    r.line()
    e0 = ((1, 1), (2, 1))
    r.line(f"trips per flow on segment {e0[0]}-{e0[1]} of C and its Ex terms (K n_f n_g)")
    fs = [f for f in c.m.FLOWS if e0 in use[f]]
    for f in fs:
        r.line(f"  {f:11s} {use[f][e0]:5.0f} trips/d")
    tot_e = 0.0
    for a, b in itertools.combinations(fs, 2):
        term = K[kidx[a], kidx[b]] * use[a][e0] * use[b][e0]
        tot_e += term
        r.line(f"  {a:11s} x {b:11s} K={K[kidx[a], kidx[b]]:.0f}  term {term:7.0f}")
    r.kv("Ex of this segment", tot_e, ".0f")
    r.save(c.OUT + "l_f1_crossings.txt")


if __name__ == "__main__":
    main()
