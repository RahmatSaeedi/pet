r"""The four worked examples of Chapter 65 (labels exm-ch65-we1, -we2, -we3, -we6).  Each is solved by hand in the
text; this program prints the numbers of the hand calculation.  Raw strings only."""
import math

import common as c
import model as m
from common import Rep as Report
from l_ready import decide

NW, CT, SE, FL = c.NW, c.CT, c.SE, c.FL
IDS, SUP = c.SY["ids"], c.SY["supplies"]


def we1():
    r = Report()
    r.line("commissioning network of twelve systems")
    for i in IDS:
        r.line(f"  {i}: feeders {[a for a, b in SUP if b == i]}, pre {NW['pre_days'][i]}, test {NW['test_days'][i]}, review {NW['review_days'][i]}")
    for nm, kw in (("both witness days", {}), ("no witness day", {"with_holds": False}),
                   ("only HV", {"slots": {"HV": NW["witness_slot_day"]["HV"]}}), ("only DR", {"slots": {"DR": NW["witness_slot_day"]["DR"]}})):
        res, L, _ = m.cpm(c.system_tasks(**kw))
        r.kv(f"length, {nm}", L, ".0f", "d")
        r.line("  test start/review end: " + " ".join(f"{i} {res['test_' + i]['ES']:.0f}/{res['rev_' + i]['EF']:.0f}" for i in IDS))
    if __name__ == "__main__":
        r.save(c.out("we1"))


def we2():
    r = Report()
    W, s = CT["weights"], CT["scores_case_b"]
    tot, a, b, v = decide(s)
    r.line("readiness score, second case")
    r.table(["row", "w", "s", "w*s"], [[k, w, x, w * x] for k, w, x in zip(CT["ids"], W, s)], ["", ".2f", ".0f", ".2f"])
    r.kv("total", tot, ".2f")
    r.kv("gate passed", b)
    i = CT["ids"].index("RP")
    r.kv("total with radiation protection at 80", tot + W[i] * (CT["gate_min"] - s[i]), ".2f")
    r.kv("lowest score this row could hide at this total", 100 - (100 - tot) / W[i], ".1f")
    r.kv("total if radiation protection were 0 and the rest as they are", tot - W[i] * s[i], ".2f")
    o = CT["ids"].index("OI")
    r.kv("total with open items at 100 instead", tot + W[o] * (100 - s[o]), ".2f")
    if __name__ == "__main__":
        r.save(c.out("we2"))


def we3():
    r = Report()
    arr, cap, K = SE["arrivals"], FL["capacity_per_week"], SE["observed_weeks"]
    _, bl = m.weekly_sim(arr, cap)
    r.line("open items: a forecast by hand after eight weeks")
    r.kv("new", arr[:K])
    r.kv("open", bl[:K])
    A, B = sum(arr[:4]), sum(arr[4:8])
    f = B / A
    r.kv("weeks 1-4, 5-8, ratio", f"{A}, {B}, {f:.3f}")
    r.kv("  counting error of the ratio", f * math.sqrt(1 / A + 1 / B), ".3f")
    r.kv("next four, the four after", f"{B * f:.1f}, {B * f * f:.1f}")
    r.kv("still to come in all", B * f / (1 - f), ".1f")
    w = f ** 0.25
    for cp in (9, 12):
        N, a, k = float(bl[K - 1]), B * (1 - w) / (1 - f) * w ** 3, K          # last fitted week of the block 5-8
        out = []
        while N >= 0.5:
            k += 1
            a *= w
            N = max(0.0, N + a - cp)
            out.append(f"{k}:{N:.1f}")
        r.kv(f"closing {cp} a week, open", " ".join(out))
    r.line("ratio changed by one and by two counting errors, 9 a week: week in which the list is empty")
    for g in (f - 0.2, f - 0.1, f, f + 0.1, f + 0.2):
        v = g ** 0.25
        N, a, k = float(bl[K - 1]), B * (1 - v) / (1 - g) * v ** 3, K
        while N > 0:
            k += 1
            a *= v
            N = max(0.0, N + a - 9)
        r.line(f"  ratio {g:.2f}: week {k}")
    r.line("weeks 5-13, new items by the constant factor: " + " ".join(f"{B * (1 - w) / (1 - f) * w ** j:.2f}" for j in range(10)))
    r.kv("no new items", bl[K - 1] / 9, ".2f", "weeks")
    r.kv("new items stay at the mean of the last three weeks", bl[K - 1] / (9 - sum(arr[5:8]) / 3), ".2f", "weeks")
    r.kv("what the series did: list empty in week", m.realised_clear_week(arr, cap))
    if __name__ == "__main__":
        r.save(c.out("we3"))


def we6():
    r = Report()
    r.line("a change in one system: tests that may have to be repeated")

    def down(i):
        s, st = {i}, [i]
        while st:
            x = st.pop()
            for a, b in SUP:
                if a == x and b not in s:
                    s.add(b)
                    st.append(b)
        return s
    tot = sum(NW["test_days"].values()) + NW["integrated_test_days"]
    for i in IDS:
        s = down(i)
        d = sum(NW["test_days"][k] for k in s) + NW["integrated_test_days"]
        r.line(f"  {i}: {len(s)} tests, {d} crew-days with the joint test ({d / tot:.2f} of {tot}); " + " ".join(k for k in IDS if k in s))
    if __name__ == "__main__":
        r.save(c.out("we6"))


if __name__ == "__main__":
    we1()
    we2()
    we3()
    we6()
