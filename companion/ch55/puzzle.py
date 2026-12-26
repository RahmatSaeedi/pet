"""The puzzle of Chapter 55: two barrels on paper.  Barrel A waits ten half-lives of F-18 and is
still above an invented level; barrel B is under it after three.  Two possible causes, switched
off one at a time; every assumed input is varied by 10, 25 and 50 per cent; and the one invented level
is replaced by three other pairs of levels, one for each nuclide."""
import itertools
import math

import common as c
import model as m

P = c.PUZ
TF, TC = c.T("F-18"), c.T("Co-58")
M = P["mass_kg"] * 1000.0
A0 = {"F-18": P["F18_A_MBq"] * 1e6 / M, "Co-58": P["Co58_A_kBq"] * 1e3 / M}
B0 = {"F-18": P["F18_B_kBq"] * 1e3 / M, "Co-58": 0.0}
TS = {"F-18": TF, "Co-58": TC}


def total(b, n, fs=1.0, fi=1.0):
    """Sum over the level at n half-lives of F-18; start scaled by fs (both nuclides), trace by fi."""
    t = n * TF
    return sum(b[k] * (fi if k == "Co-58" else 1.0) * fs * m.factor(TS[k], t) for k in b) / c.L1


def clear_time(b):
    return m.mix_time(b, {k: c.L1 for k in b}, TS)


def pairs():
    """Levels for F-18 and Co-58, Bq/g: the invented one, this book's scenario, two IAEA tables (examples)."""
    return (("one", c.L1, c.L1), ("scenario", c.scenario_level("F-18"), c.scenario_level("Co-58")),
            ("I.2", c.LEVELS["F-18"], c.LEVELS["Co-58"]), ("I.1", c.LEVELS2["F-18"], c.LEVELS2["Co-58"]))


# [start: vary]
def verdicts(fa, fm, fi, fl):
    """fa activity, fm mass, fi cobalt, fl level: each a factor near 1."""
    g = fa / fm / fl
    a10 = total(A0, 10, fs=g, fi=fi)          # barrel A after ten half-lives
    b3 = total(B0, 3, fs=g)                   # barrel B after three
    a30 = total(A0, 30, fs=g, fi=fi)          # barrel A after thirty: only cobalt is left
    return a10 > 1.0, b3 <= 1.0, a30 > 1.0
# [end: vary]


def main():
    r = c.Report()
    V = {}
    r.line("Two barrels, 10 kg each, one invented level for every nuclide")
    for nm, b in (("A", A0), ("B", B0)):
        for k_ in b:
            r.kv(f"{nm}: {k_} at the start", b[k_], ".4g", "Bq/g")
    rows = []
    for n in (0, 3, 5, 10, 12, 14, 15, 16, 20, 30):
        fa = A0["F-18"] * m.factor(TF, n * TF)
        co = A0["Co-58"] * m.factor(TC, n * TF)
        rows.append([n, n * TF / 3600, fa, co, fa + co, total(B0, n)])
    r.table(["n", "h", "A F-18", "A Co-58", "A total", "B"], rows, [".0f", ".1f", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    off_f = dict(A0, **{"F-18": 0.0})
    off_i = dict(A0, **{"Co-58": 0.0})
    low = {"F-18": B0["F-18"], "Co-58": B0["F-18"] * A0["Co-58"] / A0["F-18"]}
    keep = {"F-18": B0["F-18"], "Co-58": A0["Co-58"]}
    r.line("Switch one cause off (total after 10 half-lives; time under the level)")
    rows = []
    for key, nm, b in (("a", "barrel A as it is", A0), ("noco", "A without cobalt", off_i), ("low", "A, start as low as B", low),
                       ("keep", "F-18 as low as B", keep), ("b", "barrel B", B0)):
        t = clear_time(b)
        rows.append([nm, total(b, 3), total(b, 10), t / 3600, t / 86400, t / TF])
        V[key] = {"three": total(b, 3), "ten": total(b, 10), "h": t / 3600, "d": t / 86400, "n": t / TF}
    r.table(["case", "at 3", "at 10", "hours", "days", "in T(F-18)"], rows, ["s", ".4g", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    r.line("Verdicts under changes of activity, mass, cobalt and level")
    names = ("A above at 10", "B under at 3", "A above at 30")
    base = verdicts(1, 1, 1, 1)
    rows = []
    for p in (0.10, 0.25, 0.50):
        single = [True] * 3
        for i in range(4):
            for s in (1 - p, 1 + p):
                f = [1.0] * 4
                f[i] = s
                v = verdicts(*f)
                single = [x and (y == z) for x, y, z in zip(single, v, base)]
        together = [True] * 3
        n_ok = [0, 0, 0]
        for f in itertools.product((1 - p, 1.0, 1 + p), repeat=4):
            v = verdicts(*f)
            for j in range(3):
                n_ok[j] += v[j] == base[j]
                together[j] = together[j] and v[j] == base[j]
        for j in range(3):
            rows.append([names[j], f"{100 * p:.0f} %", "yes" if single[j] else "NO", "yes" if together[j] else "NO", f"{n_ok[j]}/81"])
            V[f"vary.{j}.{int(100 * p)}"] = [single[j], together[j], n_ok[j]]
    r.table(["verdict", "change", "each alone", "all together", "cases"], rows, ["s"] * 5)
    r.line()
    r.line("The same barrels with a level for each nuclide (sums of fractions)")
    rows = []
    V["pairs"] = {}
    for nm, lf, lc in pairs():
        lim = {"F-18": lf, "Co-58": lc}
        f, co = A0["F-18"] / 1024 / lf, A0["Co-58"] * m.factor(TC, 10 * TF) / lc
        tA, tN = m.mix_time(A0, lim, TS), m.time_to_level(TF, A0["F-18"], lf)
        V["pairs"][nm] = {"f": f, "co": co, "d": tA / 86400, "h_noco": tN / 3600, "b0": B0["F-18"] / lf, "b3": B0["F-18"] / 8 / lf}
        rows.append([nm, lf, lc, f, co, f + co, co / (f + co), tA / 86400, tN / 3600, B0["F-18"] / lf, B0["F-18"] / 8 / lf])
    r.table(["levels", "F-18", "Co-58", "A10 F", "A10 Co", "sum", "Co share"], [q[:7] for q in rows], ["s"] + [".4g"] * 6)
    r.table(["levels", "A, days", "A without Co, h", "B start", "B at 3"], [q[:1] + q[7:] for q in rows], ["s"] + [".4g"] * 4)
    wa = 1 / total(A0, 10)
    r.line()
    r.kv("A at 10: F-18 and Co-58 together must fall to this share", wa, ".4f")
    r.kv("A at 10 if only F-18 falls: cobalt alone still gives", total(off_f, 10), ".3f")
    r.kv("Co-58 left after 112 d", m.factor(TC, clear_time(A0)), ".3f")
    r.kv("A at 30: cobalt + start must fall to", 1 / total(A0, 30), ".4f")
    r.kv("B at 3: start may rise by the factor", 1 / total(B0, 3), ".3f")
    r.kv("half-lives of F-18 needed from A's start", math.log2(A0["F-18"] / c.L1), ".3f")
    r.kv("half-lives of F-18 needed from B's start", math.log2(B0["F-18"] / c.L1), ".3f")
    r.kv("Co-58 alone from its start", m.time_to_level(TC, A0["Co-58"], c.L1) / c.DAY, ".1f", "d")
    V["base"] = {"A10": total(A0, 10), "A30": total(A0, 30), "B3": total(B0, 3)}
    r.save(c.out("puzzle"))
    return V


if __name__ == "__main__":
    main()
