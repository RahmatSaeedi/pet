"""WE 40-1: six questions of a reviewer of a reactor file, the chapter of the
safety analysis report that must answer them (outline of IAEA SSG-20 (Rev. 1),
2022, appendix) and the chapter of this book that holds the method. The hand-
over key sar.map.verified_feeder_share still uses the book's older outline of
17 chapters (A-786), which design studio VI reads.
Output: expected/we1_sarmap.txt"""
from common import Report
import common as c
from sarmap import sar_map

# (question, SAR chapter, book chapters, evidence today: calc / none / plan)
QUESTIONS = [
    ("one rod stuck: does the reactor shut down", 5, [15, 36], "calc"),
    ("who may change a rod", 13, [63], "none"),
    ("pump stops: how hot does the fuel get", 16, [37], "calc"),
    ("dose rate measured above the pool", 15, [65], "none"),
    ("two experiments at the same time: any effect", 11, [57], "calc"),
    ("who pays for the dismantling", 19, [68], "none"),
]


def analyse():
    sm = sar_map()
    return sm, None, None


def main():
    r = Report()
    r.line("WE 40-1: question, SAR chapter (SSG-20 Rev. 1), book chapter")
    # [start: solve]
    for q, s, b, e in QUESTIONS:
        r.line(f"{q:<44}{s:>4}  {str(b):<10}{e}")
    r.kv("questions with a calculation today", sum(x[3] == "calc" for x in QUESTIONS), "d")
    r.kv("questions without any evidence today", sum(x[3] == "none" for x in QUESTIONS), "d")
    # [end: solve]
    sm, _, _ = analyse()
    a, b = sum(len(s["verified"]) for s in sm), sum(len(s["feeders"]) for s in sm)
    r.kv("older outline: links to a verified chapter", f"{a} of {b}")
    r.save("companion/ch40/expected/we1_sarmap.txt")


if __name__ == "__main__":
    main()
