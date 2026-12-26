"""WE 33-5: skyshine order of magnitude (single scatter, full Monte Carlo, empirical fit)."""
import math

import common as C
import l_sky as S


# [start: solve]
def solve():
    d, single, first, full = S.run(n_hist=200000)
    K, lam = S.fit(d, full)
    return d, single, first, full, K, lam
# [end: solve]


def main():
    r = C.Report()
    d, single, first, full, K, lam = solve()
    r.table(["d m", "single", "full MC", "full/single"],
            [[x, a, b, b / a] for x, a, b in zip(d, single, full["resp"])],
            [".0f", ".3e", ".3e", ".1f"])
    r.line(f"fit R = K exp(-d/lam)/d: K {K:.3e}, lam {lam:.0f} m")
    K3, lam3 = S.fit(d[:3], {"resp": full["resp"][:3]})
    r.line(f"three-point fit (first 3 distances, same method): "
           f"K {K3:.3e}, lam {lam3:.0f} m")
    y = [x * b for x, b in zip(d, full["resp"])]
    lam2 = (d[-1] - d[0]) / math.log(y[0] / y[-1])
    r.line(f"by hand from the first and the last row: R d = {y[0]:.3e} and {y[-1]:.3e},")
    K2 = y[0] * math.exp(d[0] / lam2)
    r.line(f"  lam = {lam2:.0f} m, K = {K2:.2e}")
    to_uGy_h = 1e10 * 1.602177e-10 * 3600 * 1e6
    R4 = K2 * math.exp(-400 / lam2) / 400
    r.line(f"  at 400 m: R {R4:.2e}, 1e10 photons/s give {R4 * to_uGy_h:.2e} uGy/h")
    gm = math.sqrt(full["resp"][2] * full["resp"][3]) * to_uGy_h
    r.line(f"  geometric mean of 300 and 500 m: {gm:.2e} uGy/h")
    for x, b in zip(d[1:3], full["resp"][1:3]):
        r.line(f"  at {x:.0f} m the line is {100 * (K2 * math.exp(-x / lam2) / x / b - 1):+.0f}%"
               " from the table")
    r.save("companion/ch33/expected/we5_sky.txt")


if __name__ == "__main__":
    main()
