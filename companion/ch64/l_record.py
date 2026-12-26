r"""Chapter 64, lessons g-ncr, g-trace, c-qual, g-record and h-turn: reports, chains, files."""
import math
import random
from math import comb

import common as c
import model as m
from common import Report

N, T, R, Q, TO, OV, RW = c.NCR, c.TRC, c.REC, c.Q, c.TO, c.OV, c.RW


def series():
    """24 weeks of counts; the rate steps from p0 to p1 in week shift_at (seeded)."""
    rng = random.Random(N["seed"])
    return [(t, sum(rng.random() < (N["p0"] if t < N["shift_at"] else N["p1"]) for _ in range(N["n_sub"]))) for t in range(1, N["k_periods"] + 1)]


def main():
    r = Report()
    n, p0, p1 = N["n_sub"], N["p0"], N["p1"]
    r.line("LESSON g-ncr: 100 pieces looked at each week, 4 % bad on the average")
    r.kv("sd of the count", math.sqrt(n * p0 * (1 - p0)), ".2f")
    r.kv("limit, 3 sd above", n * m.p_limits(p0, n)[1], ".2f")
    up = lambda k, p, n_=n: 1 - m.binom_cdf(k - 1, n_, p)
    r.table(["alarm from", "no change", "weeks between false alarms", "after the rise to 9 %", "weeks to alarm"],
            [[k, up(k, p0), 1 / up(k, p0), up(k, p1), 1 / up(k, p1)] for k in (7, 8, 9, 10, 11)], ["d", ".4f", ".0f", ".3f", ".1f"])
    r.kv("8 or more in at least one of 24 quiet weeks", 1 - m.binom_cdf(7, n, p0) ** 24, ".2f")
    r.kv("8 or more, if 200 are looked at", up(8, p0, 200), ".2f")
    r.line("  series: " + " ".join(str(x) for _, x in series()))
    r.kv("limit of the share: 100, 200 pieces; pieces of 200", f"{m.p_limits(p0, 100)[1]:.3f}, {m.p_limits(p0, 200)[1]:.3f}, {200 * m.p_limits(p0, 200)[1]:.1f}")
    r.kv("sd of the wandering share, points; quiet weeks: 1000 x chance of 8 or more", f"{100 * math.sqrt(p0 * (1 - p0) * N['rho_over']):.1f}; {1000 * up(8, p0):.0f}")
    f, se = m.bb_signal_prob_mc(p0, N["rho_over"], n, *m.p_limits(p0, n), c.MC["n_mc_small"], N["seed"] + 7)
    r.kv(f"false alarm if the quiet rate wanders (corr. {N['rho_over']})", f"{f:.3f} +- {se:.3f}")
    r.line()
    L, e = T["L_links"], T["e_link"]
    r.line("LESSON g-trace: eight hand-overs of one number")
    r.kv("chain intact", m.chain_intact(L, e), ".4f")
    r.kv("broken of 120, of 250", f"{120 * (1 - m.chain_intact(L, e)):.1f}, {250 * (1 - m.chain_intact(L, e)):.1f}")
    r.kv("all 120 intact", m.chain_intact(L, e) ** 120, ".3f")
    r.kv("one link 0.05, seven 0.002: broken", 1 - .95 * .998 ** 7, ".4f")
    r.kv("  the first halved; all seven halved", f"{1 - .975 * .998 ** 7:.4f}, {1 - .95 * .999 ** 7:.4f}")
    r.line()
    r.line("LESSON c-qual: six test pieces")
    for k in Q["n_coupons"]:
        r.line(f"  {k:2d} pieces: skilled pass {m.pass_prob(.02, k):.3f}, others {m.pass_prob(.12, k):.3f}, skilled among those who pass "
               f"{m.posterior_competent(.6, .02, .12, k):.3f}, mean bad share {m.passers_mean_rate(.6, .02, .12, k):.4f}")
    r.kv("mean bad share before the test", .6 * .02 + .4 * .12, ".3f")
    r.kv("0 of 6: at most", m.zero_fail_bound(6, .95), ".3f")
    r.line()
    q, mt, NF = R["q_record"], R["m_types"], R["N_components"]
    r.line("LESSON g-record: 400 files of six papers")
    r.kv("one file complete", q ** mt, ".4f")
    r.kv("mean number incomplete; papers missing", f"{NF * (1 - q ** mt):.1f}, {NF * mt * (1 - q):.0f}")
    r.kv("all complete", (q ** mt) ** NF, ".1e")
    r.kv("35 incomplete in 2 boxes of 20: two whole boxes opened, none seen", comb(18, 2) / comb(20, 2), ".3f")
    r.kv("  forty files at random, none seen", m.hyper_p_none(NF, 35, 40), ".4f")
    r.kv("  four boxes, none seen", comb(18, 4) / comb(20, 4), ".3f")
    r.line()
    qs = TO["q_types"]
    r.line("LESSON h-turn: files of six systems")
    r.kv("one component complete", m.system_p_component_complete(qs), ".4f")
    r.kv("missing papers per component", sum(1 - x for x in qs), ".2f")
    for sysn, k in zip(TO["systems"], TO["components"]):
        r.line(f"  {sysn:18s} {k:4d}  missing {k * sum(1 - x for x in qs):5.1f}  all complete {m.system_p_component_complete(qs) ** k:.1e}")
    B = OV["N_records"]
    r.table(["bad of 800", "20 read", "40 read", "80 read"], [[round(B * b)] + [m.hyper_detect(B, round(B * b), k) for k in OV["n_review"]] for b in OV["bad_fraction"]], ["d", ".3f", ".3f", ".3f"])
    r.save(c.out("l_record"))
    t = m.rework_counts(RW["N_lot"], RW["p_def"], RW["s_redefect"], RW["adj_per_repair"], RW["w_removed_kg"])
    r = Report()
    r.line("Repairs of a lot of 200 (exercise; the relation is that of Chapter 63, c-closure)")
    for k, v in t.items():
        r.kv(k, v, ".3f")
    r.save(c.out("l_repairs"))


if __name__ == "__main__":
    main()
