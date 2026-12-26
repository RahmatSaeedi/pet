"""Lesson sec-ch35-e-uncertainty: propagation of input uncertainty to the
bladder cumulated activity, by Monte Carlo and by first-order formula.
Output: expected/l_e_uncertainty.txt"""
import math
import random
import common as c
from common import Report, m, data
import l_e_bladder as lb


# [start: solve]
def sample(par, unc, rng):
    p = dict(par)
    p["urinary_fraction"] = unc["f_median"] * math.exp(
        rng.gauss(0.0, math.log(unc["f_gsd"])))
    p["rate_per_min"] = unc["k_median"] * math.exp(
        rng.gauss(0.0, math.log(unc["k_gsd"])))
    lo, hi = unc["first_void_h_range"]
    return p, rng.uniform(lo, hi)


def percentile(xs, q):
    xs = sorted(xs)
    i = q * (len(xs) - 1)
    j = int(i)
    return xs[j] + (xs[min(j + 1, len(xs) - 1)] - xs[j]) * (i - j)
# [end: solve]


def summary(par, unc):
    """Monte Carlo and first-order results for the same inputs."""
    rng = random.Random(unc["seed"])
    xs = []
    for _ in range(unc["samples"]):
        p, first = sample(par, unc, rng)
        xs.append(lb.a_tilde_s(first, p))
    sf, sk = math.log(unc["f_gsd"]), math.log(unc["k_gsd"])
    pk, pm = dict(par), dict(par)
    pk["rate_per_min"] = par["rate_per_min"] * 1.01
    pm["rate_per_min"] = par["rate_per_min"] * 0.99
    ek = (math.log(lb.a_tilde_s(2.0, pk)) - math.log(lb.a_tilde_s(2.0, pm))) / (
        math.log(1.01) - math.log(0.99))
    lo, hi = unc["first_void_h_range"]
    sv = (math.log(lb.a_tilde_s(hi, par)) - math.log(lb.a_tilde_s(lo, par))) / math.sqrt(12.0)
    s_tot = math.sqrt(sf ** 2 + (ek * sk) ** 2 + sv ** 2)
    return {"xs": xs, "sf": sf, "sk": sk, "ek": ek, "sv": sv, "s_tot": s_tot}


def main():
    par, unc = dict(data.reg("ch35.bladder")), data.reg("ch35.uncertainty")
    S = summary(par, unc)
    xs, sf, sk, ek, sv, s_tot = S["xs"], S["sf"], S["sk"], S["ek"], S["sv"], S["s_tot"]
    mid = lb.a_tilde_s(2.0, par)
    r = Report()
    r.kv("central A~ (2 h first void)", mid, ".1f")
    r.kv("samples", len(xs), ".0f")
    r.kv("median of samples", percentile(xs, 0.5), ".1f")
    r.kv("5th percentile", percentile(xs, 0.05), ".1f")
    r.kv("95th percentile", percentile(xs, 0.95), ".1f")
    p_ = c.f18()
    s_max = p_["beta_frac"] * p_["beta_mean_mev"] * m.MEV_J / par["wall_mass_kg"] * 1e9
    r.kv("the same as dose, all in the wall (mGy/MBq)",
         f"{percentile(xs, 0.05) * s_max:.3f}  {percentile(xs, 0.95) * s_max:.3f}", "")
    r.kv("5th and 95th over the median", f"{percentile(xs, 0.05) / percentile(xs, 0.5):.3f}  "
         f"{percentile(xs, 0.95) / percentile(xs, 0.5):.3f}", "")
    r.kv("95th / 5th", percentile(xs, 0.95) / percentile(xs, 0.05), ".3f")
    r.line()
    r.kv("elasticity of A~ to f", 1.0, ".3f")
    r.kv("elasticity of A~ to k", ek, ".3f")
    r.kv("log-std from the first void (approx.)", sv, ".4f")
    r.kv("first-order log-std of A~", s_tot, ".4f")
    r.kv("first-order 95th/5th = exp(2*1.645*s)", math.exp(2 * 1.645 * s_tot), ".3f")
    r.kv("share of variance from f", sf ** 2 / s_tot ** 2, ".3f")
    r.kv("share of variance from k", (ek * sk) ** 2 / s_tot ** 2, ".3f")
    r.kv("share of variance from first void", sv ** 2 / s_tot ** 2, ".3f")
    r.save("companion/ch35/expected/l_e_uncertainty.txt")


if __name__ == "__main__":
    main()
