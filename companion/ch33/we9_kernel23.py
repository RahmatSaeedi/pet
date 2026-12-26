"""WE 33-9: the Chapter 23 energy-absorption kernel with and without buildup."""
import common as C
import l_kernel as K


# [start: solve]
def solve():
    return K.ch23_kernel()
# [end: solve]


def main():
    r = C.Report()
    mu, mu_a, rows = solve()
    r.line(f"water 1.25 MeV: mu {mu:.5f}, mu_a {mu_a:.5f} per cm")
    r.table(["r cm", "mu r", "K23/K_mu", "K_buildup/K_mu"], [list(x) for x in rows],
            [".0f", ".3f", ".3f", ".3f"])
    r.save("companion/ch33/expected/we9_kernel23.txt")


if __name__ == "__main__":
    main()
