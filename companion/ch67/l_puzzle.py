r"""The opening: ten exercises, seven organisations, one pair that never met; five and seven exercises that would do."""
import itertools

import common as c
import model as m

V, ROOMS, N = 7, [tuple(r) for r in c.PZ["rooms"]], c.PZ["n_ex"]
MISS = (3, 4)
FIVE = [(0, 1, 2, 3), (0, 1, 2, 4), (0, 1, 5, 6), (2, 3, 5, 6), (3, 4, 5, 6)]
SEVEN = [(0, 1, 2, 3), (0, 1, 4, 5), (0, 2, 4, 6), (0, 3, 5, 6), (1, 2, 5, 6), (1, 3, 4, 6), (2, 3, 4, 5)]

# campus (0) in every room: the ten triples of a balanced plan on the six others, every two of them together twice
TRIPLES = [(1, 2, 3), (1, 2, 4), (1, 3, 5), (1, 4, 6), (1, 5, 6), (2, 3, 6), (2, 4, 5), (2, 5, 6), (3, 4, 5), (3, 4, 6)]
TEN = [(0,) + t for t in TRIPLES]


def once(rooms):
    return sum(x == 1 for x in m.meetings(V, rooms).values())


def lost_by_one(rooms):
    """Pairs that lose their only meeting when one exercise is cancelled, for each exercise."""
    M = m.meetings(V, rooms)
    return [sum(M[p] == 1 for p in itertools.combinations(r, 2)) for r in rooms]


if __name__ == "__main__":
    r = c.Rep()
    att, M = m.attendance(V, ROOMS), m.meetings(V, ROOMS)
    assert [p for p, x in M.items() if x == 0] == [MISS] and len(ROOMS) == N
    r.line("ten exercises on paper; rooms of four")
    r.table(["organisation", "exercises"], [[c.ORG[i], a] for i, a in enumerate(att)], ["", "d"])
    r.line("pairs that never met: " + ", ".join(f"{c.ORG[a]} - {c.ORG[b]}" for a, b in [MISS]))
    r.kv("meetings forced by the counts 5, 5", m.forced_meetings(att[3], att[4], N))
    r.line("meetings per pair: " + str(sorted(M.values())))
    r.line()
    got = m.min_cover_all(V, 4)
    r.kv("fewest exercises, exact search", len(got))
    masks = [frozenset(itertools.combinations(g, 2)) for g in itertools.combinations(range(V), 4)]
    r.kv("sets of four rooms that hold all 21 pairs",
         sum(len(a | b | d | e) == 21 for a, b, d, e in itertools.combinations(masks, 4)), "", "of 52360")
    r.kv("sets of five rooms that hold all 21 pairs",
         sum(len(a | b | d | e | f) == 21 for a, b, d, e, f in itertools.combinations(masks, 5)), "", "of 324632")
    for name, P in (("five", FIVE), ("seven", SEVEN)):
        MM = m.meetings(V, P)
        assert min(MM.values()) == (1 if name == "five" else 2)
        r.line(f"{name}: attendance {m.attendance(V, P)}, pairs met once {once(P)}, lost by one cancelled {lost_by_one(P)}")
    r.line()
    r.line("campus in every exercise: three free places for six organisations")
    six = m.min_cover_all(6, 3)
    trip = [frozenset(itertools.combinations(g, 2)) for g in itertools.combinations(range(6), 3)]
    r.kv("sets of five triples that hold all 15 pairs", sum(len(frozenset().union(*q)) == 15 for q in itertools.combinations_with_replacement(trip, 5)),
         "", "of 42504")
    r.line(f"each of the six must meet five others, two in an exercise: at least 3 attendances, 6 x 3/3 = {6 * 3 // 3}; exact search {len(six)}")
    MM = m.meetings(V, TEN)
    assert set(MM[p] for p in MM if 0 not in p) == {2} and len(TEN) == 2 * 15 // 3 and len(set(TEN)) == 10
    assert m.attendance(V, TEN) == att
    r.line(f"every pair twice: at least 2 x 15/3 = {2 * 15 // 3}; plan of ten {TEN}")
    r.line(f"its attendance {m.attendance(V, TEN)} equals the manager's column: {m.attendance(V, TEN) == att}; lost by one cancelled {lost_by_one(TEN)}")
    # the column of sums and full rooms do not force more than a+b-n (small sizes, all programmes)
    seen, low = 0, {}
    for v, k, n in ((4, 2, 4), (5, 2, 5), (5, 3, 4), (6, 3, 4)):
        low = {}
        for pr in itertools.combinations_with_replacement(list(itertools.combinations(range(v), k)), n):
            a, M2 = tuple(m.attendance(v, pr)), m.meetings(v, pr)
            d = low.setdefault(a, dict.fromkeys(M2, n))
            for p in M2:
                d[p] = min(d[p], M2[p])
        assert all(d[p] == max(0, a[p[0]] + a[p[1]] - n) for a, d in low.items() for p in d)
        seen += len(low)
    r.line(f"full rooms, four small sizes, {seen} columns of sums: the fewest meetings of every pair equal max(0, a+b-n)")
    r.save(c.out("l_puzzle"))
