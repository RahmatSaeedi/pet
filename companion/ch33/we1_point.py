"""WE 33-1: F-18 10 GBq at 1 m behind 2 cm of lead and 20 cm of concrete."""
import common as C
import l_kernel as K


# [start: solve]
def solve():
    w = K.we1()
    return [("fluence rate cm-2 s-1", f"{w['phi0']:.4g}"),
            ("unshielded kerma mGy/h", f"{w['unshielded_mGyh']:.4f}"),
            ("mu t lead", f"{w['x_pb']:.3f}"),
            ("mu t concrete", f"{w['x_co']:.3f}"),
            ("uncollided uGy/h", f"{w['uncollided_uGyh']:.4g}"),
            ("B concrete, own mfp", f"{w['B_concrete_own']:.3f}"),
            ("dose last layer uGy/h", f"{w['dose_last_uGyh']:.4g}"),
            ("dose lower bound uGy/h", f"{w['dose_lo_uGyh']:.4g}"),
            ("dose upper bound uGy/h", f"{w['dose_hi_uGyh']:.4g}")]
# [end: solve]


def main():
    r = C.Report()
    r.table(["quantity", "value"], [list(x) for x in solve()], ["s", "s"])
    r.save("companion/ch33/expected/we1_point.txt")


if __name__ == "__main__":
    main()
