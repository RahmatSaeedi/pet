"""WE 33-2: 2 m transfer line, 1 GBq/m, exact Sievert integral against the point approximation."""
import common as C
import l_kernel as K


# [start: solve]
def solve():
    return K.line_source()
# [end: solve]


def main():
    r = C.Report()
    r.table(["a m", "exact uGy/h", "point uGy/h", "ratio"], [list(x) for x in solve()],
            [".1f", ".4g", ".4g", ".4f"])
    r.line()
    s = C.reg("line_source")
    b = float(C.m.make_medium("lead").mu(0.511)) * s["lead_cm"]
    r.line(f"behind {s['lead_cm']} cm of lead (b = {b:.3f}), uncollided")
    half = s["length_m"] * 50.0
    r.table(["a m", "uGy/h", "with/without"],
            [[x[0], x[1] * C.m.sievert_line(x[0] * 100, -half, half, b) / C.m.sievert_line(x[0] * 100, -half, half, 0.0),
              C.m.sievert_line(x[0] * 100, -half, half, b) / C.m.sievert_line(x[0] * 100, -half, half, 0.0)]
             for x in solve()], [".1f", ".4g", ".4f"])
    r.line()
    b, rows = K.line_with_buildup()
    r.line(f"the same with the buildup factor of lead (0.5 MeV), B({b:.3f}) = {K.b_lastlayer('lead', b):.3f}")
    r.table(["a m", "uncollided", "B(X/cos) inside", "B(X) outside", "outside/inside"],
            [[a, u, i, o, o / i] for a, u, i, o in rows], [".1f", ".4g", ".4g", ".4g", ".3f"])
    r.save("companion/ch33/expected/we2_line.txt")


if __name__ == "__main__":
    main()
