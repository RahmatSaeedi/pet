"""The opening puzzle and its answer: 77 cm of concrete, a wide 1 MeV beam and a
detector behind the wall that counts photons (cached runs of wall_runs.py)."""
import math

import common as C
import wall_runs as W
from common import m

N0 = 1.0e7                    # incident photons the story counts with


# [start: solve]
def solve():
    d = W.load()["puzzle"]["concrete 77 cm"]
    s = C.reg("opening_wall")
    mu = float(m.make_medium("concrete").mu(s["energy_MeV"]))
    X = mu * s["thickness_cm"]
    unc = math.exp(-X)
    coll = [d[f"coll{i}"] for i in range(1, 12)]
    spec = [d[f"spec{i}"] for i in range(20)]
    mean_E = sum((i + 0.5) / 20 * v for i, v in enumerate(spec)) / sum(spec)
    return {"mu": mu, "X": X, "unc": unc, "num": d["number"], "se_num": d["se_number"], "coll": coll,
            "spec": spec, "mean_E": mean_E, "B": d["B"], "se_B": d["se_B"], "ratio": d["number"] / unc,
            "B_energy": d["B_energy"], "k_mean": float(m.air_kerma_response(mean_E) / m.air_kerma_response(1.0))}
# [end: solve]


def main():
    r = C.Report()
    v = solve()
    r.line(f"mu {v['mu']:.5f} /cm, X = {v['X']:.3f}, exp(-X) = {v['unc']:.4e}")
    r.line(f"per {N0:.0e} incident photons behind the wall:")
    r.line(f"  never collided {N0 * v['unc']:.1f}")
    r.line(f"  collided       {N0 * v['num']:.1f}  (se {N0 * v['se_num']:.1f})")
    r.line(f"  all / law      {1 + v['ratio']:.2f}   (collided per uncollided {v['ratio']:.2f})")
    r.line(f"  in air kerma: B = {v['B']:.2f} (se {v['se_B']:.2f})")
    r.line(f"  mean energy of the collided photons {v['mean_E']:.3f} MeV")
    r.line("two reasons for the step from the count to the kerma:")
    r.line(f"  count {1 + v['ratio']:.2f} -> energy alone {v['B_energy']:.2f} -> energy and slant (1/cos) {v['B']:.2f}")
    r.line(f"  k(mean energy) / k(1 MeV) = {v['k_mean']:.3f}")
    c = v["coll"]
    r.line(f"  2 to 4 collisions {sum(c[1:4]) / sum(c):.1%}, 5 or more {sum(c[4:]) / sum(c):.1%}, "
           f"11 or more {c[10] / sum(c):.1%}")
    r.line()
    r.line("collisions before leaving the wall, photons per 1e7")
    r.table(["collisions", "photons", "share"],
            [["11+" if i == 10 else str(i + 1), N0 * c, c / sum(v["coll"])] for i, c in enumerate(v["coll"])],
            ["s", ".1f", ".1%"])
    r.line()
    r.line("energy of the collided photons")
    q = [sum(v["spec"][i:i + 4]) / sum(v["spec"]) for i in range(0, 20, 4)]
    r.table(["MeV", "share"], [[f"{0.2 * i:.1f}-{0.2 * i + 0.2:.1f}", x] for i, x in enumerate(q)], ["s", ".1%"])
    r.save("companion/ch33/expected/l_puzzle.txt")


if __name__ == "__main__":
    main()
