"""Lesson d-mc: one photon followed by hand through a concrete wall of four mean
free paths.  The random numbers and the two scattering angles (45 degrees to one
side, 45 degrees back) are chosen for the example."""
import math

import common as C
from common import m

U = (0.30, 0.27, 0.04)
ANGLE = 45.0
X_WALL = 4.0


# [start: solve]
def solve():
    med = m.make_medium("concrete")
    mu = lambda E: float(med.mu(E))   # noqa: E731
    keep = lambda E: E / (1 + E / m.ME_C2 * (1 - math.cos(math.radians(ANGLE))))   # noqa: E731
    t = X_WALL / mu(1.0)
    E1, E2 = keep(1.0), keep(keep(1.0))
    s = [-math.log(u) / mu(e) for u, e in zip(U, (1.0, E1, E2))]
    z1 = s[0]
    z2 = z1 + s[1] * math.cos(math.radians(ANGLE))
    return {"t": t, "E": (1.0, E1, E2), "mu": tuple(mu(e) for e in (1.0, E1, E2)), "s": s, "z": (z1, z2),
            "left": t - z2, "exits": s[2] > t - z2}
# [end: solve]


def follow_many(t, n, seed=1):
    """The ten-line program of the lesson, for a wide beam on a concrete wall:
    share of photons that come out behind after at least one collision."""
    import random as rnd
    import numpy as np
    med = m.make_medium("concrete")
    rnd.seed(seed)
    rng = np.random.default_rng(seed)
    random = rnd.random
    mu = lambda E: float(med.mu(E))   # noqa: E731
    compton_share = lambda E: float(med.mu(E, "incoh") / med.mu(E))   # noqa: E731

    def scatter(E, c):
        a = float(m.kn_sample_cos(np.array([E]), rng)[0])
        phi = 2 * math.pi * random()
        return E / (1 + E / m.ME_C2 * (1 - a)), a * c + math.sqrt(max((1 - a * a) * (1 - c * c), 0)) * math.cos(phi)

    def follow(t):
        E, x, c, n = 1.0, 0.0, 1.0, 0       # energy, depth, cosine, collisions
        while True:
            x += -math.log(random()) / mu(E) * c
            if x > t:
                return E, n                  # out through the back face
            if x < 0 or random() > compton_share(E) or E < 0.03:
                return None                  # back out, or absorbed
            E, c = scatter(E, c)
            n += 1
    out = [follow(t) for _ in range(n)]
    return sum(1 for o in out if o and o[1] > 0) / n


def main():
    r = C.Report()
    v = solve()
    r.line(f"wall {v['t']:.3f} cm; collisions at depth {v['z'][0]:.3f} and {v['z'][1]:.3f} cm; left {v['left']:.3f} cm")
    r.table(["flight", "E MeV", "mu 1/cm", "u", "-ln u", "s cm"],
            [[i + 1, v["E"][i], v["mu"][i], U[i], -math.log(U[i]), v["s"][i]] for i in range(3)],
            ["d", ".4f", ".5f", ".2f", ".3f", ".3f"])
    r.line(f"the third flight leaves the wall: {v['exits']}")
    r.save("companion/ch33/expected/l_history.txt")


if __name__ == "__main__":
    main()
