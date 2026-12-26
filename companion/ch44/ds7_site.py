"""DS-VII tasks 1 and 2: the cell, the break-even weights, and the numbers the site hands over.
Output: expected/ds7_site.txt"""
import ds7_lib as d

NAMES = ["seismic", "flood", "population", "water", "access"]


def main():
    r = d.Report()
    _, F, w, K = d.cells()
    o, s, U, n = d.rank()
    a, b, c = d.top()
    r.line(f"task 1: {n} cells kept; cell one {s[a]:.4f}, cell two {s[b]:.4f}, cell three {s[c]:.4f}")
    r.table(["criterion", "w", "u1", "u2", "data 1", "data 2", "data 3"],
            [[NAMES[i], w[i], U[a, i], U[b, i], F[a, i], F[b, i], F[c, i]] for i in range(5)],
            ["", ".2f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line()
    r.line("cell one stays first while the weight (others in proportion) is between")
    r.table(["criterion", "base", "from", "to", "change %"],
            [[NAMES[i], w[i], *t, "" if t == (0, 1) else f"{100 * ((t[0] if t[0] > 0 else t[1]) / w[i] - 1):+.0f}"]
             for i in range(5) for t in [d.weight_turn(i)]], ["", ".2f", ".4f", ".4f", ""])
    r.line("steps of the test that change the first cell (weight i becomes f times itself, the others share the rest):")
    nm = {b: "two", c: "three"}
    for i, f, k in d.weight_steps():
        r.line(f"  {NAMES[i]} x {f:.2f} = {w[i] * f:.3f}: first is cell {nm.get(k, k)}")
    r.line(f"  all five weights up or down by 10 % together: {d.corners()} of 32 cases put cell two first")
    for j in (0, 2, 3, 4):
        r.line(f"  what the flood weight loses goes only to {NAMES[j]}: enough at -{100 * d.flood_to(j):.1f} %")
    r.line(f"  flood weight 7 % lower: acceleration of cell one {100 * d.pga_with_flood(0.93):.1f} % higher is enough")
    for which in ("pga", "margin"):
        v, x, k = d.limit_turn(which)
        r.line(f"  exclusion limit on {which} lowered to {v:.3f} ({100 * x:.1f} %): first is cell {nm.get(k, k)}")
    e = d.rank(w=[1] * 5)[0]
    r.line(f"  equal weights: first cell index {e[0]}, second {e[1]} (cell two = {b})")
    r.line()
    r.line("one datum of one cell changed (kept cells and ranges recomputed)")
    for i in range(5):
        for nm, cell in (("one", a), ("two", b)):
            for sg in (1, -1):
                t = d.datum_turn(i, cell, sg, 0.5)
                if t:
                    r.line(f"  {NAMES[i]}, cell {nm}: {100 * t[0]:+.1f} % -> {t[1]:.3f}; first is index {t[2]}")
    r.line()
    ok = [k for k in range(70, 151) if d.common_pga(k / 100)[0] == a]
    r.line(f"the same factor on the acceleration of every cell: cell one first for {len(ok)} of 81 factors between 0.70 and 1.50; "
           f"first failure above 1: {min(k for k in range(100, 151) if k not in ok) / 100}; below 1: {[k / 100 for k in range(70, 100) if k not in ok]}")
    r.line("  the limit multiplied by the same factor: cell one first at every factor 1.1 to 1.5: "
           + str(all(d.common_pga(k / 100, True)[0] == a for k in range(110, 151))) + f"; factor 1.49 with the fixed limit: {d.common_pga(1.49)[1]} cells kept")
    r.line("flood level higher by d at all cells")
    r.table(["d m", "kept", "lead", "margin 1", "margin 2", "two kept", "flood weight"],
            [[x, *[d.river_up(x)[k] for k in ("n", "lead", "margin_one", "margin_two", "two_in", "flood_weight")],]
             for x in (0.0, 0.5, 1.0, 1.5, 1.9, 1.91, 2.45, 2.61, 3.3, 4.6)], [".2f", "d", ".4f", ".2f", ".2f", "", ".3f"])
    r.kv("cell one first at all of them", str(all(d.river_up(x / 20)["first"] == a for x in range(0, 93))))
    r.line()
    q = d.R("ds7.weight_draws")
    r.line("random weights: concentration, share of cell one, of cell two, mean relative s.d. of a weight")
    for k in q["concentrations"]:
        p1, p2, sd = d.draws(k, q["n"])
        r.line(f"  {k:5d}  {p1:.3f}  {p2:.3f}  {sd.min():.2f} to {sd.max():.2f}")
    r.line()
    h = d.handed()
    r.line("task 2")
    r.line(f"PGA {h['a475']:.4f} {h['a2475']:.4f} {h['a1e4']:.4f} g; local slope {h['slope']:.3f}")
    r.line(f"river {h['z100']:.3f} {h['z1e4']:.3f} m; Gumbel scale {h['scale']:.4f} m; law of the river {h['truth']:.3f} m, higher by {h['truth'] - h['z1e4']:.3f}")
    r.line(f"wind {h['v']:.2f} m/s, gust {h['gust']:.2f} m/s")
    for x in d.STEPS:
        g, z = d.frequency_factor(x)
        r.line(f"  level {100 * x:.0f} % higher: ground {g:.2f} times rarer, river {z:.2f} times rarer; pressure x {(1 + x) ** 2:.2f}")
    c1, c2 = d.capacity_ratio()
    r.kv("median capacity over 1e-4 level for 1e-5, curve of Ch 42", c1, ".3f")
    r.kv("same integral, power law of Ch 41", c2, ".3f")
    d.save("ds7_site", r)


if __name__ == "__main__":
    main()
