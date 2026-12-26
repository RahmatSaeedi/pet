"""WE 33-6: lead-equivalent thickness of lead glass."""
import common as C
import l_glass as G


# [start: solve]
def solve():
    return G.equivalence()
# [end: solve]


def main():
    r = C.Report()
    r.table(["E MeV", "mu glass", "mu lead", "Pb-eq mm", "T glass"], [list(x) for x in solve()],
            [".3f", ".3f", ".3f", ".3f", ".2e"])
    r.save("companion/ch33/expected/we6_glass.txt")


if __name__ == "__main__":
    main()
