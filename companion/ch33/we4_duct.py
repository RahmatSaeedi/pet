"""WE 33-4: the bent duct by the albedo method and by transport (illustrative)."""
import common as C
import l_duct as D


# [start: solve]
def solve():
    v = D.duct()
    return v, v["hand"], v["mc"] / v["hand"]
# [end: solve]


def main():
    r = C.Report()
    v, one, f = solve()
    r.table(["quantity", "value"],
            [["open air at 5 m, uGy/h", f"{v['open_uGyh']:.4g}"], ["end wall ratio", f"{v['hand_end']:.3e}"],
             ["facing wall ratio", f"{v['hand_face']:.3e}"], ["floor and ceiling ratio", f"{v['hand_floor']:.3e}"],
             ["four surfaces", f"{one:.3e}"],
             ["four surfaces, uGy/h", f"{one * v['open_uGyh']:.3e}"], ["transport ratio", f"{v['mc']:.3e}"],
             ["transport, uGy/h", f"{v['mc'] * v['open_uGyh']:.3e}"], ["transport / four", f"{f:.2f}"]], ["s", "s"])
    r.save("companion/ch33/expected/we4_duct.txt")


if __name__ == "__main__":
    main()
