"""Lesson sec-ch35-f-robust: how often each wall is the optimum when alpha,
capital cost and the unshielded dose are uncertain, and the expected regret
of fixing a choice now. Output: expected/l_f_robust.txt"""
import math
import random
import common as c
from common import Report, m, data
import alara_opts as ao


# [start: solve]
def allowed_costs(opts, alpha_pSv, crf, cap_mult, dose_mult, cons,
                  persons, base_dose):
    """Annual cost X + alpha S of each option meeting the constraint."""
    out = {}
    for o in opts:
        ind = base_dose * dose_mult * o["B"]
        if ind <= cons:
            out[o["name"]] = (o["capital"] * cap_mult[o["name"]] * crf
                              + alpha_pSv / 1000.0 * ind * persons)
    return out
# [end: solve]


def main():
    rows, alpha, crf = ao.options()
    so = data.reg("ch35.shield_options")
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    rb = data.reg("ch35.robust_alara")
    rng = random.Random(rb["seed"])
    names = [o["name"] for o in rows]
    count = {n: 0 for n in names}
    regret = {n: 0.0 for n in names}
    ok = {n: 0 for n in names}
    lg = lambda gsd: rng.gauss(0.0, math.log(gsd))
    n = rb["samples"]
    share = data.reg("ch35.constraint_budget")["shares"]["pet_uptake_scanner"] * cons
    both_a = both_b = every_a = every_b = 0.0        # regrets of A and B over the same draws
    ok_share = 0
    for _ in range(n):
        a = alpha * math.exp(lg(rb["alpha_gsd"]))
        cm = {nm: math.exp(lg(rb["capital_gsd"])) for nm in names}
        dm = math.exp(lg(rb["dose_gsd"]))
        cs = allowed_costs(rows, a, crf, cm, dm, cons, so["persons"],
                           so["unshielded_mSv_per_person_a"])
        best = min(cs, key=cs.get)
        count[best] += 1
        full = allowed_costs(rows, a, crf, cm, dm, 1e9, so["persons"], so["unshielded_mSv_per_person_a"])
        every_a += full["A"]
        every_b += full["B"]
        ok_share += 0.05 * so["unshielded_mSv_per_person_a"] * dm <= share
        if "A" in cs:
            both_a += cs["A"] - cs[best]
            both_b += cs["B"] - cs[best]
        for k, v in cs.items():
            ok[k] += 1
            regret[k] += v - cs[best]
    r = Report()
    r.kv("samples", n, ".0f")
    r.kv("alpha median (per person-Sv)", alpha, ".0f")
    r.line()
    r.table(["option", "P(best)", "P(allowed)", "mean regret"],
            [[k, count[k] / n, ok[k] / n, regret[k] / max(ok[k], 1)] for k in names],
            ["", ".4f", ".4f", ".0f"])
    r.line()
    r.line("A against B over the same draws")
    r.kv("mean regret of A and of B where A meets the constraint", f"{both_a / ok['A']:.0f}  {both_b / ok['A']:.0f}", "")
    r.kv("B dearer than A there, on average", (both_b - both_a) / ok["A"], ".0f")
    r.kv("B dearer than A over all draws, on average", (every_b - every_a) / n, ".0f")
    r.kv(f"P(B meets the share {share:.1f} mSv/a)", ok_share / n, ".4f")
    r.line()
    se = math.sqrt(count["A"] / n * (1 - count["A"] / n) / n)
    r.kv("standard error of P(A best)", se, ".4f")
    pa = ok["A"] / n
    r.kv("standard error of P(A allowed)", math.sqrt(pa * (1 - pa) / n), ".5f")
    r.kv("formula P(A allowed)", m.norm_cdf(math.log(cons / (so["unshielded_mSv_per_person_a"] * 0.2)) / math.log(rb["dose_gsd"])), ".5f")
    r.save("companion/ch35/expected/l_f_robust.txt")


if __name__ == "__main__":
    main()
