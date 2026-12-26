"""WE 40-7: four change requests of the reactor (if it is built) in the four
safety categories of IAEA SSG-24 (Rev. 1), paras 3.11 to 3.34, written here as
three questions asked in order. Output: expected/we7_changes.txt"""
from common import Report

# (request, beyond licence/analysis or new hazard, changes OLC or procedure, any effect)
CHANGES = [
    ("new target material in the core", True, True, True),
    ("longer interval between two tests of a channel", False, True, True),
    ("pump bearing of another maker, same data sheet", False, False, True),
    ("new paint on the office door", False, False, False),
]
NAMES = {1: "major", 2: "significant", 3: "minor", 4: "none"}


# [start: solve]
def category(beyond: bool, olc: bool, effect: bool) -> int:
    """The first question answered yes decides."""
    if beyond:
        return 1
    if olc:
        return 2
    return 3 if effect else 4
# [end: solve]


def main():
    r = Report()
    r.line("WE 40-7: change requests and safety category (SSG-24 Rev. 1)")
    for n, *q in CHANGES:
        k = category(*q)
        r.line(f"{n:<48}{k}  {NAMES[k]}")
    r.save("companion/ch40/expected/we7_changes.txt")


if __name__ == "__main__":
    main()
