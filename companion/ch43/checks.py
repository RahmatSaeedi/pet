"""Chapter 43 verification table: each row names the two routes and what DIFFERS
between them (D-928, D-935). Output: expected/checks.txt and checks.json."""
import itertools
import json
import math
import os
import numpy as np
import common as c
from common import Report, m, ROOT
from l_e2_adjacency import affinity, LAY_A
from l_f2_unavoidable import main as _f2  # noqa: F401
import l_g1_gates as g1
from l_c4_campus import thickness_for
from l_extra import slab_thickness


EXTRA = {}


def rows():
    out = []
    # 1 travel cost, two implementations
    p = m.perm_from_grid(LAY_A)
    M = affinity()
    xy = m.positions(p)
    j2 = sum(M[i, k] * (abs(xy[i][0] - xy[k][0]) + abs(xy[i][1] - xy[k][1]))
             for i in range(11) for k in range(i + 1, 11))
    out.append(("J(A): per-flow sum vs merged matrix", m.travel_cost(p), j2,
                "re-run", "same trips and distances, summed in another order"))
    # 2 exhaustive vs swap descent
    perms, tot = m.all_costs()
    pd, jd, _ = m.two_opt(p)
    out.append(("min J: 9! enumeration vs swap descent", float(tot.min()), jd,
                "consistency", "same objective; a different SEARCH, so it can fail to agree"))
    # 3 interleaving expectation
    K, ko = m.conflict_K()
    kidx = {f: k for k, f in enumerate(ko)}
    flows = ["people", "material", "product", "waste"]
    pairs = list(itertools.combinations(flows, 2))
    wsum = sum(K[kidx[a], kidx[b]] for a, b in pairs)
    tot_i = 0.0
    for order in itertools.permutations(range(8)):
        ch = {f: (order[2 * i], order[2 * i + 1]) for i, f in enumerate(flows)}
        tot_i += sum(K[kidx[a], kidx[b]] for a, b in pairs if m.chords_interleave(*ch[a], *ch[b]))
    out.append(("mean weighted crossings: sumK/3 vs enumeration", wsum / 3.0, tot_i / 40320,
                "same model, exact vs numerical", "closed counting argument vs all 40320 orders"))
    # 4 gate overlaps
    t = m.reg("traffic")
    gs = m.gate_streams()
    f = m.overlaps_per_hour(gs["lam_clin"], t["clinical_gate_occupancy_s"], gs["lam_ind"],
                            t["industrial_gate_occupancy_s"])
    sims = [g1.simulate(gs["lam_clin"], t["clinical_gate_occupancy_s"], gs["lam_ind"],
                        t["industrial_gate_occupancy_s"], 2000, s) for s in range(5)]
    se = float(np.std(sims, ddof=1) / len(sims) ** 0.5)
    EXTRA["gate overlaps/h: formula vs simulation"] = dict(se=se, n=5 * 2000)
    out.append(("gate overlaps/h: formula vs simulation", f, float(np.mean(sims)),
                "same model, exact vs numerical",
                f"5 runs x 2000 h; se {se:.4f}; gap {abs(f - np.mean(sims)) / se:.1f} se"))
    # 5 cascade loop
    s = m.reg("pressure_cascade")["step_Pa"]
    ok, rng, _ = m.cascade_ranges(s, False)
    out.append(("DISP-RADC min drop: hand 4s vs Floyd-Warshall", 4 * s, float(rng[("DISP", "RADC")][0]),
                "same model, exact vs numerical", "loop sum by hand vs all-pairs shortest path"))
    # 6 boundary: closed form vs bisection
    d1 = m.published(34, "uptake_room.D1_annual_at_1m")
    r_cf = m.boundary_radius(1.0, 20.0)
    lo, hi = 0.01, 50.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if m.dose_at(mid, 20.0) > 1.0:
            lo = mid
        else:
            hi = mid
    out.append(("r_sup at 20 cm: closed form vs root of D(r)", r_cf, lo, "re-run",
                "same formula, solved two ways"))
    # 7 Chapter 34 transmission
    goal, d_m = 0.1, 2.5
    b_here = goal * d_m ** 2 / d1
    b34 = m.published(34, "barrier.uptake_room.B_required")
    out.append(("tau for 0.1 mSv/a at 2.5 m: here vs Chapter 34", b_here, b34, "consistency",
                "both read D1 from Chapter 34; only the algebra is independent"))
    # 8 slab Monte Carlo (Chapter 34) vs infinite-medium buildup
    b_face = 1.5 ** 2 / d1
    out.append(("concrete for 1 mSv/a at 1.5 m: slab MC vs point buildup (cm)", slab_thickness(b_face),
                thickness_for(d1, 1.5, 1.0),
                "fuller physics", "finite slab with air behind it against an infinite medium"))
    # 9 gross area
    rows_, ratio = m.space()
    out.append(("gross total: sum of net/eta vs net total/eta_mean",
                sum(x[3] for x in rows_), sum(x[1] for x in rows_) / (sum(x[1] for x in rows_) / sum(x[3] for x in rows_)),
                "re-run", "identical by algebra; guards the table sum"))
    # 10 single retrofit PV by hand
    cst = m.reg("expansion_costs")
    a = cst["expansion_area_per_scanner_m2"] * cst["cost_per_m2_gross"]
    hand = (a * cst["retrofit_multiplier"] + cst["scanner_fitout_per_unit"]
            + cst["disruption_per_year_of_works"]) / (1 + cst["discount_rate"]) ** 8
    prog = 0.0
    r_ = cst["discount_rate"]
    prog = (a * cst["retrofit_multiplier"] / (1 + r_) ** 8 + cst["scanner_fitout_per_unit"] / (1 + r_) ** 8
            + cst["disruption_per_year_of_works"] / (1 + r_) ** 8)
    out.append(("one retrofit at year 8, PV: hand vs term-by-term", hand, prog, "re-run",
                "algebraic regrouping only"))
    return out


def main():
    r = Report()
    data = []
    tab = []
    for name, a, b, kind, diff in rows():
        rel = abs(a - b) / abs(a) if a else 0.0
        tab.append([name[:44], a, b, rel])
        row = dict(name=name, a=float(a), b=float(b), rel=float(rel), kind=kind, differs=diff)
        if name in EXTRA:
            row.update(EXTRA[name])
            row["diff_over_se"] = float((a - b) / EXTRA[name]["se"])
        data.append(row)
    r.table(["check", "route 1", "route 2", "rel diff"], tab, ["", ".5g", ".5g", ".1e"])
    r.save(c.OUT + "checks.txt")
    with open(os.path.join(ROOT, c.OUT + "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
