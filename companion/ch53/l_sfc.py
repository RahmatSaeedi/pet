"""Lesson d-sfc: the single-failure criterion as a brute-force check of a
structure function. Two generic trip architectures; no real design is meant.

Components fail in the DANGEROUS mode (do not trip when asked). The function
'trip on demand' is evaluated for every subset of failed components; a minimal
failed set of size 1 violates the criterion.
"""
import itertools

import common as c
from homayoun.report import Report


def vote(flags, k):
    return sum(flags) >= k


def arch_a(failed):
    """Three channels (sensor, logic), one 2oo3 voter, ONE output relay."""
    ch = [not (f"S{i}" in failed or f"L{i}" in failed) for i in (1, 2, 3)]
    v = vote(ch, 2) and "V" not in failed
    return v and "R" not in failed


def arch_b(failed):
    """Same channels, TWO voters each with its own relay, 1oo2 into the
    release (either relay opening releases the rods)."""
    ch = [not (f"S{i}" in failed or f"L{i}" in failed) for i in (1, 2, 3)]
    t1 = vote(ch, 2) and "V1" not in failed and "R1" not in failed
    t2 = vote(ch, 2) and "V2" not in failed and "R2" not in failed
    return t1 or t2


def arch_c(failed):
    """As B but both relays share one control-power supply P."""
    return arch_b(failed) and "P" not in failed


def minimal_cutsets(fun, comps, kmax=3):
    found = []
    for k in range(1, kmax + 1):
        for sub in itertools.combinations(comps, k):
            s = set(sub)
            if any(set(f) <= s for f in found):
                continue
            if not fun(s):
                found.append(sub)
    return found


r = Report()
A = ["S1", "S2", "S3", "L1", "L2", "L3", "V", "R"]
B = ["S1", "S2", "S3", "L1", "L2", "L3", "V1", "V2", "R1", "R2"]
Cc = B + ["P"]
res = {}
for name, fun, comps in (("A", arch_a, A), ("B", arch_b, B), ("C", arch_c, Cc)):
    cuts = minimal_cutsets(fun, comps, 3)
    sizes = {k: sum(1 for x in cuts if len(x) == k) for k in (1, 2, 3)}
    res[name] = (cuts, sizes)
    r.line(f"architecture {name}: {len(comps)} components, minimal cut sets "
           f"of size 1/2/3 = {sizes[1]}/{sizes[2]}/{sizes[3]}")
    r.line("  single failures that defeat the function: "
           + (", ".join(x[0] for x in cuts if len(x) == 1) or "none"))
    pairs = [x for x in cuts if len(x) == 2]
    r.line("  first pairs: " + (" ".join("+".join(p) for p in pairs[:5]) or "none"))
r.line()
r.line("the other direction: single SAFE failures that trip with no demand")


def sp_a(f):
    ch = [("S%d" % i in f) or ("L%d" % i in f) for i in (1, 2, 3)]
    return (vote(ch, 2) or "V" in f) or "R" in f


def sp_b(f):
    ch = [("S%d" % i in f) or ("L%d" % i in f) for i in (1, 2, 3)]
    t1 = vote(ch, 2) or "V1" in f or "R1" in f
    t2 = vote(ch, 2) or "V2" in f or "R2" in f
    return t1 or t2


def sp_c(f):
    return sp_b(f) or "P" in f


spur = {}
for name, fun, comps in (("A", sp_a, A), ("B", sp_b, B), ("C", sp_c, Cc)):
    singles = [x for x in comps if fun({x})]
    spur[name] = singles
    r.line(f"architecture {name}: single safe failures that trip: {len(singles)}  ({', '.join(singles)})")
r.line()
r.line("degraded modes: one of three channels bypassed (two channels remain)")
for name, n2, k2 in (("bypass = tripped: 1oo2", 2, 1), ("bypass removed: 2oo2", 2, 2)):
    comps2 = ["S1", "S2", "L1", "L2"]

    def f2(failed, k2=k2):
        ch = [not (("S%d" % i in failed) or ("L%d" % i in failed)) for i in (1, 2)]
        return vote(ch, k2)
    sg = [x for x in comps2 if not f2({x})]
    r.line(f"{name}: single dangerous failures defeating it: {len(sg)}")
    c.publish(**{f"sfc_degraded_{n2}oo{k2}_singles": len(sg)})
r.line()
r.line("(a safe failure in a sensor or logic unit raises that channel flag;")
r.line(" the spurious-trip rate that follows is the subject of lesson d-spur)")
r.save(c.out("l_sfc"))
c.publish(sfc_sp_A=len(spur["A"]), sfc_sp_B=len(spur["B"]), sfc_sp_C=len(spur["C"]), sfc_A_singles=res["A"][1][1], sfc_B_singles=res["B"][1][1], sfc_C_singles=res["C"][1][1],
          sfc_B_pairs=res["B"][1][2], sfc_A_pairs=res["A"][1][2], sfc_C_pairs=res["C"][1][2])
