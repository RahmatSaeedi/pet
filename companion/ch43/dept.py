"""Chapter 43 running case: the clinical department of six rooms on a corridor.

Teaching drawing, not a design. Three square rooms on each side of a straight
corridor, a patient door at the west end and a service door at the east end.
Slots 0,1,2 lie north (west to east), 3,4,5 south (west to east). Distances run
from door to door inside the corridor. A route is a line from one door to
another; every door lies on the edge of the corridor, so two routes MUST cross
when their four ends alternate along that edge.
"""
import itertools
import math

import common as c

D = c.data.reg("ch43.department")
ROOMS = list(D["rooms"])
PITCH = float(D["room_side_m"])
CW = float(D["corridor_width_m"])
STAFF = {tuple(x[:2]): float(x[2]) for x in D["staff_trips"]}
PAT = {tuple(x[:2]): float(x[2]) for x in D["patient_trips"]}
BAG = {tuple(x[:2]): float(x[2]) for x in D["bag_trips"]}
ENDS = ("E", "V")
RING = {0: 1, 1: 2, 2: 3, 5: 5, 4: 6, 3: 7}


def plan(text):
    """'RHK/WSU' -> {room: slot}."""
    return {ch: i for i, ch in enumerate(text.replace("/", ""))}


def name(p):
    q = sorted(p, key=p.get)
    return "".join(q[:3]) + "/" + "".join(q[3:])


def dist(p, a, b, pitch=PITCH, cw=CW):
    """Metres from door to door: along the corridor plus, if the doors face
    each other, its width. An end door sits half a room beyond the last door."""
    def x(z):
        return -pitch / 2 if z == "E" else 2.5 * pitch if z == "V" else (p[z] % 3) * pitch
    along = abs(x(a) - x(b))
    if a in ENDS or b in ENDS:
        return along if (a in ENDS and b in ENDS) else along + cw / 2
    return along + (cw if (p[a] < 3) != (p[b] < 3) else 0.0)


def walk(p, trips=STAFF, **kw):
    return sum(n * dist(p, a, b, **kw) for (a, b), n in trips.items())


def ring(p, z):
    return 0 if z == "E" else 4 if z == "V" else RING[p[z]]


def alternate(p, r1, r2):
    a, b, u, v = (ring(p, z) for z in (*r1, *r2))
    if len({a, b, u, v}) < 4:
        return False
    lo, hi = sorted((a, b))
    return (lo < u < hi) != (lo < v < hi)


def crossings(p, pat=PAT, bag=BAG):
    return [(r, s) for r in pat for s in bag if alternate(p, r, s)]


def ncross(p, pat=PAT, bag=BAG):
    return len(crossings(p, pat, bag))


def bag_passes(p, pat=PAT, bag=BAG):
    """Times a day a bag passes over a patient route: each crossing counted
    with the bag trips of its waste route."""
    return sum(bag[s] for _, s in crossings(p, pat, bag))


def swap(p, x):
    q = dict(p)
    q[x[0]], q[x[1]] = q[x[1]], q[x[0]]
    return q


def all_plans():
    for q in itertools.permutations(ROOMS):
        yield {z: i for i, z in enumerate(q)}


A = plan(D["plan_A"])
B = swap(swap(A, "WK"), "UH")
SWAPS = ["".join(x) for x in itertools.combinations(ROOMS, 2)]


def meetings_per_day(p, tau_s, day_h, pat=PAT, bag=BAG):
    """Expected overlaps a day of a bag and a patient on crossing routes; each
    patient route carries its own number of patients (eq-ch43-overlap)."""
    return sum(pat[r] * bag[s] * 2 * tau_s / (day_h * 3600.0) for r, s in crossings(p, pat, bag))
