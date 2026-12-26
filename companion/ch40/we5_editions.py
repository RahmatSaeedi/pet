"""WE 40-5: audit of a short reference list (editions checked 2026-12-24 in the
documents themselves: each new edition names the one it supersedes; SSG-20 of
2012 carries the note on its own cover). Output: expected/we5_editions.txt"""
from common import Report

ROWS = [  # cited, year, current, year, named in the (fictional) licence
    ("SSR-3", 2016, "SSR-3", 2016, True),
    ("SSG-20", 2012, "SSG-20 (Rev. 1)", 2022, False),
    ("SSG-24", 2012, "SSG-24 (Rev. 1)", 2022, True),
    ("GSR Part 2", 2016, "GSR Part 2", 2016, False),
    ("NS-G-4.4", 2008, "SSG-83", 2023, False),
]


def main():
    r = Report()
    r.line("WE 40-5: cited edition, current edition, named in the licence?")
    # [start: solve]
    for a, y, b, z, lic in ROWS:
        r.line(f"{a:<12}{y}  {b:<17}{z}  {'yes' if lic else 'no':<4}"
               f"{'current' if (a, y) == (b, z) else 'superseded'}")
    old = [x for x in ROWS if (x[0], x[1]) != (x[2], x[3])]
    r.kv("superseded", len(old), "d")
    r.kv("superseded and named in the licence", sum(x[4] for x in old), "d")
    # [end: solve]
    r.save("companion/ch40/expected/we5_editions.txt")


if __name__ == "__main__":
    main()
