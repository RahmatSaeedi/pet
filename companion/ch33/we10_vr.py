"""WE 33-10: figure of merit and the S_N cross-check (variance reduction)."""
import common as C
import l_vr as V


# [start: solve]
def solve():
    return V.slab_compare()
# [end: solve]


def main():
    r = C.Report()
    ref, res = solve()
    r.line(f"S_N (Chapter 7) transmission {ref:.4e}")
    r.table(["method", "T", "rel se", "hits", "Mflights", "FOM"],
            [[x["method"], x["T"], x["se"] / x["T"] if x["T"] else float("nan"), x["hits"],
              x["flights"] / 1.0e6, x["fom"]] for x in res],
            ["s", ".3e", ".3f", ".0f", ".2f", ".3g"])
    r.line("FOM = 1/(rel se^2 x Mflights); cost = flights tracked (reproducible)")
    r.save("companion/ch33/expected/we10_vr.txt")


if __name__ == "__main__":
    main()
