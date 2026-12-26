"""WE 33-8: plane beam on a finite wall against the point source in an infinite medium."""
import common as C
import l_slab as L


# [start: solve]
def solve():
    return [(q,) + r for q in L.MEDIA for r in L.compare(q)]
# [end: solve]


def main():
    r = C.Report()
    rows = [[q, x, b, se / b, binf, binf / b - 1.0] for q, x, b, se, binf in solve()]
    r.table(["1 MeV", "mfp", "B slab", "rel se", "B point", "point/slab-1"], rows,
            ["s", ".0f", ".3f", ".3f", ".3f", "+.1%"])
    r.save("companion/ch33/expected/we8_slab.txt")


if __name__ == "__main__":
    main()
