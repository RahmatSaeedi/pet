"""Lesson d3: two layers.  Three hand rules for the buildup factor of 2 cm of
lead and 20 cm of concrete (WE 33-1) against transport through the real wall in
both orders (cached runs of wall_runs.py, group layers, 0.511 MeV)."""
import common as C
import l_kernel as K
import wall_runs as W


# [start: solve]
def solve():
    w = K.we1()
    d = W.load()["layers"]
    x_pb, x_co = w["x_pb"], w["x_co"]
    b = K.b_lastlayer
    rules = {
        "all in lead": b("lead", x_pb + x_co),
        "all in concrete": b("concrete", x_pb + x_co),
        "concrete, own depth": b("concrete", x_co),
        "lead, own depth": b("lead", x_pb),
        "product": b("lead", x_pb) * b("concrete", x_co),
    }
    mc = {k: (d[k]["B"], d[k]["se_B"]) for k in d}
    return w, rules, mc
# [end: solve]


def main():
    r = C.Report()
    w, rules, mc = solve()
    r.line(f"X lead {w['x_pb']:.3f}, X concrete {w['x_co']:.3f}; uncollided {w['uncollided_uGyh']:.4f} uGy/h")
    r.table(["hand rule", "B", "uGy/h"], [[k, v, v * w["uncollided_uGyh"]] for k, v in rules.items()],
            ["s", ".3f", ".3f"])
    r.line()
    r.table(["transport", "B", "rel se", "uGy/h"],
            [[k, b, s / b, b * w["uncollided_uGyh"]] for k, (b, s) in mc.items() if "then" in k],
            ["s", ".3f", ".3f", ".3f"])
    r.table(["one layer only", "B", "rel se"],
            [[k, b, s / b] for k, (b, s) in mc.items() if "then" not in k], ["s", ".3f", ".3f"])
    r.save("companion/ch33/expected/l_layers.txt")


if __name__ == "__main__":
    main()
