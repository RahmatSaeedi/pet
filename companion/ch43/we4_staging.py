"""WE 43-4 (E): expansion staging options. Where the cheapest option changes:
modular surcharge and discount-rate sweeps, and the expected value over three
scenarios (A-851, A-852). Output: expected/we4_staging.txt"""
import copy
import common as c
from common import Report, m


def pv_with(opt, scn, **over):
    """Option PV with register overrides (changes the model's reg for the call)."""
    orig = c.m.reg
    def patched(name):
        v = copy.deepcopy(orig(name))
        if name == "expansion_costs":
            v.update(over)
        return v
    c.m.reg = patched
    try:
        return c.m.option_npv(opt, scn)[0] / 1e6
    finally:
        c.m.reg = orig


def main():
    r = Report()
    probs = {"low": 0.25, "base": 0.5, "high": 0.25}
    # [start: solve]
    def ev(opt, **over):
        return sum(p * pv_with(opt, s, **over) for s, p in probs.items())
    rows = [[o, ev(o)] for o in ("retrofit", "provision", "modular")]
    # [end: solve]
    r.table(["option", "expected PV"], rows, ["", ".3f"])
    r.line()
    r.line("modular surcharge sweep (expected PV)")
    sw = []
    for mu in (0.05, 0.10, 0.15, 0.20, 0.30, 0.40):
        sw.append([mu, ev("provision"), ev("modular", modular_extra_fraction=mu)])
    r.table(["surcharge", "provision", "modular"], sw, [".2f", ".3f", ".3f"])
    lo, hi = 0.15, 0.60
    for _ in range(50):
        mid = (lo + hi) / 2
        if ev("modular", modular_extra_fraction=mid) < ev("provision"):
            lo = mid
        else:
            hi = mid
    r.kv("surcharge where modular = provision", lo, ".4f")
    r.line()
    r.line("discount rate sweep (expected PV, retrofit / provision / modular)")
    rr = []
    for dr in (0.03, 0.07, 0.12):
        rr.append([dr] + [ev(o, discount_rate=dr) for o in ("retrofit", "provision", "modular")])
    r.table(["rate", "retrofit", "provision", "modular"], rr, [".2f", ".3f", ".3f", ".3f"])
    r.line()
    for s in probs:
        vals = {o: pv_with(o, s) for o in ("retrofit", "provision", "modular")}
        r.kv(f"cheapest in {s}", min(vals, key=vals.get), "", f"{min(vals.values()):.2f}")
    r.save(c.OUT + "we4_staging.txt")


if __name__ == "__main__":
    main()
