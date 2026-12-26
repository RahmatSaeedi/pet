"""Lesson sec-ch41-f-review: a review that finds nothing. Poisson finding counts, the
likelihood ratio of a zero-finding review, and the book's own finding rate (A-811).
Output: expected/l_f_review.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("review_model")
    lam = v["defect_density_per_100kB"] * v["size_kB"] / 100.0
    r = Report()
    r.line("a review of a document with an expected defect count")
    r.kv("expected defects in the document", lam, ".1f")
    r.line()
    # [start: solve]
    r.line("e (share found)  expected findings  P(no finding)")
    for e in v["e_levels"]:
        r.line(f"{e:12.2f}{e * lam:18.2f}{m.p_zero(e, lam):16.3e}")
    pc, pd = m.p_zero(v["e_cursory"], lam), m.p_zero(v["e_careful"], lam)
    r.line()
    r.kv("P(zero | cursory, e=0.05)", pc, ".4f")
    r.kv("P(zero | careful, e=0.60)", pd, ".3e")
    r.kv("likelihood ratio cursory : careful", pc / pd, ".3e")
    for prior in (0.5, 0.1, 0.01):
        post = m.posterior_cursory(prior, v["e_cursory"], v["e_careful"], lam)
        r.kv(f"P(cursory | zero), prior {prior}", post, ".6f")
    # [end: solve]
    s = c.snap()["reviews"]
    per = sorted(x["must"] for x in s["chapters"].values())
    mb = sum(s["bytes_by_kind"].values()) / 1e6
    n = sum(s["kinds"].values()) + s["unlocated"]
    r.line()
    c.header(r, "the book's own review findings, chapters with a uniform list")
    r.kv("MUST items counted", n, "d")
    r.kv("MB of chapter text behind them", mb, ".2f")
    r.kv("items per MB", n / mb, ".1f")
    r.kv("items per chapter, min / median / max", f"{per[0]} / {per[len(per) // 2]} / {per[-1]}")
    r.save("companion/ch41/expected/l_f_review.txt")


if __name__ == "__main__":
    main()
