"""Lesson sec-ch41-e-escape: the book's own defect-escape data, read from the reader
reviews of Chapters 1-31 (snapshot of 2026-12-03). Output: expected/l_e_escape.txt"""
import common as c
from common import Report


def main():
    s = c.snap()["reviews"]
    r = Report()
    c.header(r, "MUST FIX items of the reader reviews, by the file they point at")
    r.line()
    # [start: solve]
    r.kv("review files", s["files_total"], "d")
    r.kv("parsed (uniform MUST FIX list)", s["files_parsed"], "d")
    r.kv("items counted", sum(s["kinds"].values()) + s["unlocated"], "d")
    r.kv("items with no file named", s["unlocated"], "d")
    r.line()
    r.line("kind              items   MB of text   items per MB")
    sz = s["bytes_by_kind"]
    for k in ("theory", "examples", "derivations", "tools", "campus",
              "pitfalls_summary", "exercises", "references", "goals",
              "scope"):
        n = s["kinds"].get(k, 0)
        mb = sz.get(k, 0) / 1e6
        r.line(f"{k:<18}{n:5d}{mb:13.3f}{(n / mb if mb else 0):14.1f}")
    LATE = ("tools", "campus", "pitfalls_summary", "exercises",
            "references", "scope")
    late = sum(s["kinds"].get(k, 0) for k in LATE)
    latemb = sum(sz.get(k, 0) for k in LATE) / 1e6
    BODY = ("theory", "examples", "derivations", "goals")
    body = sum(s["kinds"].get(k, 0) for k in BODY)
    bodymb = sum(sz.get(k, 0) for k in BODY) / 1e6
    r.line()
    r.kv("late-written files: items per MB", late / latemb, ".1f")
    r.kv("lessons, examples, derivations: per MB", body / bodymb, ".1f")
    per = sorted(v["must"] for v in s["chapters"].values())
    r.kv("chapters with a parsed review", len(per), "d")
    r.kv("MUST items per chapter, median", per[len(per) // 2], "d")
    r.kv("MUST items per chapter, min / max", f"{per[0]} / {per[-1]}")
    # [end: solve]
    r.save("companion/ch41/expected/l_e_escape.txt")
    return s


if __name__ == "__main__":
    main()
