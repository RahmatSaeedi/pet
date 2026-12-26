"""Lesson sec-ch41-f-bim: one fact written in k places; pairs that can disagree, and the
book's own count of equal values published under two owners (A-809).
Output: expected/l_f_bim.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("duplicates")
    p = v["p_stale_per_place"]
    r = Report()
    r.line("one fact kept in k places; each copy stale with probability p")
    r.kv("p (per copy)", p, ".3f")
    r.line()
    # [start: solve]
    r.line("k   pairs  P(some copy stale)  P(copies disagree)")
    for k in v["n_places"]:
        r.line(f"{k:<4d}{m.pairs(k):5d}{m.p_any_stale(k, p):17.4f}"
               f"{m.p_disagree(k, p):20.4f}")
    # [end: solve]
    h = c.snap()["handover"]
    r.line()
    c.header(r, "the book's own hand-over files")
    r.kv("leaf keys published", h["leaf_keys"], "d")
    r.kv("values equal across two chapters", h["cross_chapter_equal_values"], "d")
    r.kv("keys read by another chapter", h["keys_read_by_another_chapter"], "d")
    r.save("companion/ch41/expected/l_f_bim.txt")


if __name__ == "__main__":
    main()
