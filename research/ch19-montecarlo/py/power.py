"""Power by position from the Monte Carlo maps (Chapter 19, and the pair of Chapter 15).

Reads  out/<state><seed>.mesh (neutron production per plate and 0.35 cm strip, four quadrants folded)
and    out/<state><seed>.ax   (the same by height, 1 cm layers: core / edge strip above the trap / hot plates / element / control)
Writes results/peaks.txt, results/axial.txt, results/strip-above-trap.txt.
F = power of a strip of real meat over the core mean (551 plates x 18 strips of 0.35 cm).
"""
import glob, os, numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT, RES = os.path.join(HERE, "out"), os.path.join(HERE, "results")
NAMES = {"w-out": "water trap, rods out", "w-half": "water trap, four blades half in", "al-out": "aluminium block, rods out"}


def load(st):
    m = [np.loadtxt(f) for f in sorted(glob.glob(f"{OUT}/{st}[0-9].mesh"))]
    a = [np.loadtxt(f) for f in sorted(glob.glob(f"{OUT}/{st}[0-9].ax"))]
    return [M / 4 / (A[:, 0].sum() / (551 * 18)) for M, A in zip(m, a)], a


def est(Fs, f):
    """mean over the seeds, and half their difference (as a standard error of the mean of two)"""
    v = np.array([f(F) for F in Fs])
    return v.mean(), v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")


QTY = [  # plates k = 0.. from the centre line, strips j = 0.. from the centre line; meat of the element above the trap: j = 13..30
    ("above the trap: edge strip (3.5 mm), central 8 plates", lambda F: F[:4, 13].mean()),
    ("above the trap: mean over the width, same plates", lambda F: F[:4, 13:31].mean()),
    ("above the trap: middle of the width, same plates", lambda F: F[:4, 20:24].mean()),
    ("beside the trap: plate cut by the boundary (half its meat), x 2", lambda F: 2 * F[11, :9].mean()),
    ("beside the trap: first whole plate, middle 2.8 cm", lambda F: F[12, :4].mean()),
    ("beside the trap: first whole plate, mean over the width", lambda F: F[12, :9].mean()),
    ("beside the trap: second whole plate, mean over the width", lambda F: F[13, :9].mean()),
    ("beside the trap: channel between these two (mean of both)", lambda F: F[12:14, :9].mean()),
]
REG = {"45 % above the trap": (0, 23, 11, 33, 92), "45 % half beside the trap": (11, 23, 0, 11, 23), "control element": (23, 46, 11, 33, 68),
       "5 % at the corner (SFE-1)": (23, 46, 33, 55, 92), "5 % at the edge": (46, 69, 11, 33, 92)}


def cross(Fs, r):
    """three largest strips chosen in one run and read in the other (no bias towards lucky strips)"""
    a, b, c, d, _ = r
    G = [F[a:b, c:d].copy() for F in Fs]
    if r[0] == 11:
        for g in G: g[0] = 0                              # leave out the cut plate
    o = [G[1 - i].ravel()[np.argsort(G[i].ravel())[-3:]].mean() for i in (0, 1)]
    return np.mean(o), abs(o[0] - o[1]) / 2


def smooth(a):
    s = np.arange(60.)
    return np.array([np.polyval(np.polyfit(s[max(0, i-5):i+6] - s[i], a[max(0, i-5):i+6], 2), 0) for i in range(60)])


def main():
    D = {s: load(s) for s in NAMES}
    with open(f"{RES}/peaks.txt", "w", encoding="utf-8", newline="\n") as o:
        o.write("power of a strip of real meat over the core mean; value +- standard error from the two seeds\n")
        for s, n in NAMES.items():
            Fs = D[s][0]
            if not Fs: continue
            o.write(f"\n== {n}  ({len(Fs)} runs)\n")
            for q, f in QTY:
                v, e = est(Fs, f); o.write(f"{q:66s} {v:6.3f} +- {e:.3f}\n")
            if len(Fs) > 1:
                d = (Fs[0] - Fs[1])[:23, 13:31] / (Fs[0] + Fs[1])[:23, 13:31] * 2
                o.write(f"noise of one strip in one run: {100 * d.std() / np.sqrt(2):.1f} %\n")
                o.write("element                     F_R     three largest strips, chosen in one run and read in the other\n")
                for r, t in REG.items():
                    v, e = est(Fs, lambda F: F[t[0]:t[1], t[2]:t[3]].sum() * 4 / 18 / t[4]); w, u = cross(Fs, t)
                    o.write(f"{r:26s} {v:5.3f} +- {e:.3f}   {w:5.2f} +- {u:.2f}\n")
    f = np.mean([F[:4, 13:31].mean(0) for F in D["w-out"][0]], 0)
    np.savetxt(f"{RES}/strip-above-trap.txt", np.c_[np.arange(18) * 3.5 + 1.75, f], fmt="%.2f %.4f",
               header="distance from the meat edge (mm), power over the core mean; water trap, rods out, central 8 plates")
    for s, n in (("w-out", "water"), ("al-out", "aluminium")):           # mean of the seeds, format of research/ch15-montecarlo
        m = [np.loadtxt(f) for f in sorted(glob.glob(f"{OUT}/{s}[0-9].mesh"))]
        if m: np.savetxt(f"{RES}/map-{n}-rods-out.txt", sum(m) / len(m), fmt="%.5E")
    qm, h, dT, Tin = 22.926e4, 17011., 9.626, 38.                     # chapter 19: mean flux W/m2, h, rise of the mean channel (K), inlet
    with open(f"{RES}/axial.txt", "w", encoding="utf-8", newline="\n") as o:
        o.write("axial shape (1 cm layers, quadratic smoothing over 11) and the wall temperature it gives\n"
                "s: distance from the middle along the flow (down); T_w = 38 + F (9.626 x share above + q f/h), q = 22.93 W/cm2, h = 17011; the three end layers are left out\n")
        for s, n in NAMES.items():
            A = D[s][1]
            if not A: continue
            o.write(f"\n== {n}\n{'column':34s}{'peak':>14s}{'at s':>7s}{'upper half':>12s}   hottest wall for F = 1.876 and 2.10: T_w, share above, s\n")
            for c, t in enumerate(("core", "edge strip above the trap", "central 8 plates above the trap", "element above the trap", "control element")):
                p, up = [], []
                for a in A:
                    g = smooth(a[:, c][::-1]); g /= g.mean(); p.append(g[3:57].max()); up.append(a[30:, c].sum() / a[:, c].sum())
                g = smooth(sum(a[:, c] for a in A)[::-1]); g /= g.mean(); cum = (np.cumsum(g) - g / 2) / 60; x = np.arange(60) - 29.5
                r = ""
                for F in (1.876, 2.10):
                    T = Tin + F * (dT * cum + qm * g / h); i = 3 + T[3:57].argmax(); r += f"  {T[i]:5.1f} {cum[i]:.3f} {x[i]:5.1f}"
                e = np.std(p, ddof=1) / np.sqrt(len(p)) if len(p) > 1 else np.nan
                o.write(f"{t:34s}{np.mean(p):7.3f} +-{e:.3f}{x[3 + g[3:57].argmax()]:7.1f}{np.mean(up):12.3f}   {r}\n")


main()
