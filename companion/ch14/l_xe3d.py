"""Where does the added xenon appear? A three-dimensional look at the benchmark
core after a shutdown (lesson sec-ch14-e-place).

The hand calculation of the chapter is a ONE-POINT model: one flux, one iodine
density and one xenon density for the whole core, and the worth W x share with
W = 1.5 (l_coreworth.py). This program gives every mesh cell its own xenon:

  * two-group diffusion with the constants of Chapter 10 (EIR, TECDOC-233
    App. F-3), quarter core in x-y and half core in z;
  * the benchmark's burnup map at the start of the cycle, and the same map with
    5 % more burnup in every element at the end of the cycle;
  * equilibrium: X = gamma F/(lam_X + sig_X phi_2) in every cell, solved
    together with the flux at full power;
  * after the stop: iodine and xenon of every cell decay by their own clock;
    the core is solved again with the xenon of that hour.

What it tests and what it does not: it shares the group constants, the yields
and the xenon cross section with the hand calculation. It tests only the PLACE
of the xenon. Its own k is a few per cent above ANL's (printed below), so only
differences of reactivity are used. The graphite removal cross section is the
PUBLISHED one: with it the model agrees with the Monte Carlo test of the added
xenon (l_xemc.py). The table shows what the corrected value of Chapter 10
(A-189) changes. That test does not say which constant is right for graphite:
with the corrected one, k itself is closer to the Monte Carlo value.

    python companion/ch14/l_xe3d.py          # fine and coarse mesh (minutes)
    python companion/ch14/l_xe3d.py coarse   # coarse mesh only, writes nothing

It runs longer than two minutes, so run_all.py leaves it out; the test and the
hand-over read its expected file.
"""
from __future__ import annotations

import csv
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import common as c
import l_coreworth as cw
import lib_de
from common import data, model
from homayoun.chapters import load
from homayoun.report import Report

PCM, H = lib_de.PCM, model.HOUR
ROWS = ["bu5", "bu10", "bu29", "bu48"]      # burned rows of the constants table
PHI_TABLE = 4.1e13      # thermal flux at which the table was made (its note)
HOURS = [2, 4, 6, 8.4, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 34, 40, 62]
CSV = os.path.join(c.HERE, "..", "..", "diagrams", "data", "ch14-xe3d-line.csv")


# ----------------------------------------------------------- group constants
class Constants:
    """[D1, D2, Sa1, Sa2, nuSf1, nuSf2, S12] of fuel, control, water, graphite."""

    def __init__(self, xe: dict, corrected_graphite: bool = False):
        c10 = load(10, "common")
        self.xe = xe
        self.b = [data.reg("hrr_xs2g.burnups_pct")[i] for i in (1, 2, 3, 4)]
        mats = [c10.fuel(r) for r in ROWS]
        self.tab = np.array([self._row(m) for m in mats])
        self.water = self._row(c10.water())
        self.graphite = self._row(c10.graphite(corrected_graphite))
        self.f = c.control_fraction()              # 17 of 23 plates

    @staticmethod
    def _row(m) -> np.ndarray:
        return np.array([m.D1, m.D2, m.Sa1, m.Sa2, m.nSf1, m.nSf2, m.S12], float)

    def fuel(self, burnup: float) -> np.ndarray:
        """Standard element, WITHOUT the equilibrium xenon that the published
        rows contain. Above 48.36 % the last row is used."""
        p = np.array([np.interp(burnup, self.b, self.tab[:, i]) for i in range(7)])
        x = self.xe
        p[3] -= x["g"] * p[5] / x["nu"] * PHI_TABLE / (PHI_TABLE + x["phiX"])
        return p

    def control(self, burnup: float) -> np.ndarray:
        """Control element with its absorber withdrawn: fuel and water mixed."""
        a, w, f = self.fuel(burnup), self.water, self.f
        p = f * a + (1 - f) * w
        p[0], p[1] = 1 / (f / a[0] + (1 - f) / w[0]), 1 / (f / a[1] + (1 - f) / w[1])
        return p

    def ends(self) -> np.ndarray:
        """Water with 20 % metal above and below the fuel."""
        p = 0.8 * self.water
        p[0], p[1] = self.water[0] / 0.8, self.water[1] / 0.8
        return p


# ----------------------------------------------------------------- the core
def edges(parts) -> np.ndarray:
    e = [0.0]
    for length, n in parts:
        e += list(e[-1] + length * np.arange(1, n + 1) / n)
    return np.array(e)


def zone(x: float, y: float, burned: float) -> tuple[str, float]:
    """Material and burnup of the quarter map: trap in the centre, pitch
    8.1 cm in x and 7.7 cm in y (map of hrr.bol_burnup_map_pct)."""
    if y < 3.85:
        if x < 4.05:
            return "trap", 0.0
        if x < 24.3:
            return "fuel", (45.0 if x < 16.2 else 25.0) + burned
    elif y < 11.55:
        if x < 8.1:
            return "fuel", 45.0 + burned
        if x < 16.2:
            return "control", 25.0 + burned
        if x < 24.3:
            return "fuel", 5.0 + burned
    elif y < 19.25:
        if x < 16.2:
            return "fuel", (25.0 if x < 8.1 else 5.0) + burned
    elif y < 26.95 and x < 16.2:
        return "graphite", 0.0
    return "water", 0.0


class Core:
    def __init__(self, const: Constants, burned: float, m: int):
        self.const = const
        parts = ([(4.05, m), (4.05, m), (8.1, 2 * m), (8.1, 2 * m), (20, 12)],
                 [(3.85, m), (7.7, 2 * m), (7.7, 2 * m), (7.7, 2 * m), (14, 8)],
                 [(30, 10), (15, 7), (12, 4)])
        e = [edges(p) for p in parts]
        self.x, self.y, self.z = [(q[1:] + q[:-1]) / 2 for q in e]
        self.d = [np.diff(q) for q in e]
        self.shape = tuple(len(q) for q in self.d)
        dx, dy, dz = self.d
        self.vol = dx[:, None, None] * dy[None, :, None] * dz[None, None, :]
        self.p = np.zeros((7,) + self.shape)
        self.isf = np.zeros(self.shape)            # fuelled share of the cell
        self.bu = np.zeros(self.shape)
        low, high = self.z < 30, self.z > 45
        for i, x in enumerate(self.x):
            for j, y in enumerate(self.y):
                kind, b = zone(x, y, burned)
                col = {"trap": lambda: const.water, "water": lambda: const.water,
                       "graphite": lambda: const.graphite,
                       "fuel": lambda: const.fuel(b),
                       "control": lambda: const.control(b)}[kind]()
                self.p[:, i, j, :] = const.ends()[:, None]
                self.p[:, i, j, low] = col[:, None]
                self.p[:, i, j, high] = const.water[:, None]
                if kind in ("fuel", "control"):
                    self.isf[i, j, low] = 1.0 if kind == "fuel" else const.f
                    self.bu[i, j, low] = b
        self.fuelled = self.isf > 0
        v = self.vol.ravel()
        self.nf = self.p[4].ravel() * v, self.p[5].ravel() * v
        self.s12 = self.p[6].ravel() * v
        self.a1 = self._factor(self.p[0], self.p[2] + self.p[6])
        self.k2 = self._leak(self.p[1])
        self.phi = None

    def _leak(self, diff):
        """Finite-volume leakage matrix: reflection at the symmetry planes,
        zero incoming current on the outside."""
        idx = np.arange(self.vol.size).reshape(self.shape)
        dx, dy, dz = self.d
        areas = (dy[None, :, None] * dz[None, None, :],
                 dx[:, None, None] * dz[None, None, :],
                 dx[:, None, None] * dy[None, :, None])
        r, s, v, diag = [], [], [], np.zeros(self.shape)
        for ax in range(3):
            n = self.shape[ax]
            form = [1, 1, 1]
            form[ax] = n
            half = self.d[ax].reshape(form) / 2 / diff
            lo, hi, last = [[slice(None)] * 3 for _ in range(3)]
            lo[ax], hi[ax], last[ax] = slice(0, n - 1), slice(1, n), slice(n - 1, n)
            lo, hi, last = tuple(lo), tuple(hi), tuple(last)
            g = areas[ax] / (half[lo] + half[hi])
            diag[lo] += g
            diag[hi] += g
            r += [idx[lo].ravel(), idx[hi].ravel()]
            s += [idx[hi].ravel(), idx[lo].ravel()]
            v += [-g.ravel()] * 2
            diag[last] += (areas[ax] / (half[last] + 2.0))
        n = self.vol.size
        m = sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(s))), (n, n))
        return m, diag

    def _factor(self, diff, removal, leak=None):
        m, diag = leak or self._leak(diff)
        a = m + sp.diags((diag + removal * self.vol).ravel())
        return sla.splu(a.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                        options=dict(SymmetricMode=True))

    def solve(self, dsa, tol: float = 1e-8):
        """k and fluxes with the extra thermal absorption dsa (1/cm)."""
        a2 = self._factor(None, self.p[3] + dsa, self.k2)
        if self.phi is None:
            self.phi = (np.ones(self.vol.size),) * 2
        src = self.nf[0] * self.phi[0] + self.nf[1] * self.phi[1]
        src, k = src / src.sum(), 1.0
        for it in range(600):
            f1 = self.a1.solve(src)
            f2 = a2.solve(self.s12 * f1)
            new = self.nf[0] * f1 + self.nf[1] * f2
            k, err = new.sum(), abs(new.sum() - k)
            src = new / k
            if err < tol and it > 8:
                break
        self.phi = f1, f2
        return k, f1.reshape(self.shape), f2.reshape(self.shape)

    def mean(self, q) -> float:
        """Mean over the fuelled volume of a quantity per cm3 of cell."""
        return float((q * self.vol).sum() / (self.isf * self.vol).sum())


# -------------------------------------------------------- xenon in each cell
def run(state: str, mesh: int, corrected_graphite: bool = False, hours=HOURS) -> dict:
    """Equilibrium and the hours after the stop, flux level of ANL."""
    inp = lib_de.xe_inputs(state)
    core = Core(Constants(inp, corrected_graphite), 5.0 * (state == "eol"), mesh)
    k0, f1, f2 = core.solve(0.0 * core.vol)
    sx, lx, li = inp["sx"], inp["lamX"], inp["lamI"]
    for _ in range(8):
        scale = inp["phi"] / core.mean(f2 * core.isf)
        ph = f2 * scale
        fis = (core.p[4] * f1 + core.p[5] * f2) * scale / inp["nu"]
        xe = inp["g"] * fis / (lx + sx * ph) * core.fuelled
        io = inp["gI"] * fis / li
        k, f1, f2 = core.solve(sx * xe)
    prod = float(((core.p[4] * f1 + core.p[5] * f2) * core.vol).sum())
    share = float((sx * xe * f2 * core.vol).sum()) / prod
    worth = 1 / k - 1 / k0
    out = dict(state=state, core=core, inp=inp, k0=k0, k=k, worth=worth * PCM,
               share=share * PCM, W=worth / share, xe=xe, io=io, ph=ph, fis=fis,
               k_inf_like=prod)

    def of_mean(atoms):             # the same atoms, spread evenly on the fuel
        return core.isf * core.mean(atoms)

    ku = core.solve(sx * of_mean(xe))[0]
    out["uniform_eq"] = (1 / ku - 1 / k0) * PCM
    xs, rows = [], []
    for h in hours:
        t = h * H
        xt = model.xe_after_shutdown(io, xe, li, lx, t)
        kt = core.solve(sx * xt)[0]
        extra = (1 / kt - 1 / k) * PCM
        rows.append([h, core.mean(xt) / core.mean(xe), extra])
        if h == 8.4:
            kv = core.solve(sx * of_mean(xt))[0]
            out["uniform_peak"] = (1 / kv - 1 / ku) * PCM
    out["rows"] = np.array(rows, float)
    out["peak"] = float(out["rows"][:, 2].max())
    return out


def dead_time(out: dict, excess: float) -> float:
    """Last hour at which the added xenon equals the excess (linear)."""
    h, _, e = out["rows"].T
    i = [n for n in range(len(h) - 1) if e[n] > excess >= e[n + 1]][-1]
    return float(h[i] + (e[i] - excess) / (e[i] - e[i + 1]) * (h[i + 1] - h[i]))


def at(out: dict, hour: float) -> float:
    h, _, e = out["rows"].T
    return float(e[list(h).index(hour)])


def places(out: dict) -> list[list]:
    """Relative power and thermal flux of groups of elements."""
    c_, pw = out["core"], out["fis"]
    mean_p = c_.mean(pw)
    yy, xx = np.meshgrid(c_.y, c_.x)
    xx, yy = xx[:, :, None], yy[:, :, None]
    half = (xx > 4.05) & (xx < 8.1) & (yy < 3.85) & c_.fuelled
    four = (xx < 8.1) & (yy > 3.85) & (yy < 11.55) & c_.fuelled
    # quarter model: one half element is cut once by the x axis, the element
    # above the trap once by the y axis, so plain volume means are right
    sets = [("two halves beside the trap", half), ("four above and below", four),
            ("the six positions", half | four)]
    for b in sorted(set(c_.bu[c_.fuelled])):
        sets.append((f"all elements with {b:.0f} %", (c_.bu == b) & c_.fuelled))
    rows = []
    for name, q in sets:
        v = c_.vol * q
        rows.append([name, float((pw * v).sum() / (c_.isf * v).sum()) / mean_p,
                     float((out["ph"] * v).sum() / v.sum()) / out["inp"]["phi"]])
    return rows


def write_line(out: dict) -> None:
    """Xenon and iodine along the long axis, mid-height, over the core mean."""
    c_ = out["core"]
    xe, io = (out[q][:, 0, 0] / c_.mean(out[q]) for q in ("xe", "io"))
    rows = [(x, a, b) for x, a, b, f in zip(c_.x, xe, io, c_.fuelled[:, 0, 0]) if f]
    gap = [(0.0, float("nan"), float("nan"))]        # the trap: no fuel there
    full = [(-x, a, b) for x, a, b in reversed(rows)] + gap + rows
    with open(CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["x", "xe", "io"])
        for x, a, b in full:
            w.writerow([f"{x:.3f}", f"{a:.4f}", f"{b:.4f}"])


def report(fine: dict, coarse: dict, other: dict) -> Report:
    r = Report()
    r.line("Xenon in every mesh cell: two-group diffusion of the benchmark core")
    r.line("(worths in pcm, positive size; 'one-point' = W x share with W = 1.5)")
    rows = []
    for st in ("bol", "eol"):
        o, s = fine[st], cw.state(st)
        rows.append([st.upper(), o["k0"], o["k"], o["share"], o["worth"], o["W"],
                     o["uniform_eq"], s["worth"] * PCM])
    r.table(["state", "k no Xe", "k Xe", "share", "worth", "W", "uniform", "one-pt"],
            rows, ["", ".4f", ".4f", ".0f", ".0f", ".2f", ".0f", ".0f"])
    r.line("uniform: the same number of atoms spread evenly over the fuel")
    r.line()
    r.line("Added xenon after the stop")
    rows = []
    for st in ("bol", "eol"):
        o, s = fine[st], cw.state(st)
        for h, atoms, e in o["rows"]:
            x = cw.xe_ratio(s, h)
            one = s["worth"] * (x - 1) * PCM
            rows.append([st.upper(), h, atoms, x, e, one, e / one if one > 99 else 0])
    r.table(["state", "t h", "atoms", "atoms 1-pt", "added", "one-pt", "ratio"], rows,
            ["", ".1f", ".3f", ".3f", ".0f", ".0f", ".2f"])
    r.line("atoms: in the core, over the equilibrium number; ratio 0 = not given")
    r.line()
    sm = cw.weekend()
    sat = [q for q in sm["rows"] if q[0].startswith("Sat")][0]
    ex = sm["excess"]
    mon = [q for q in sm["rows"] if q[0].startswith("Mon")][0]
    rows = []
    for st, name in (("bol", "peak BOL"), ("eol", "peak EOL")):
        s = cw.state(st)
        rows.append([name, s["worth"] * (s["ratio"] - 1) * PCM, fine[st]["peak"],
                     coarse[st]["peak"], other[st]["peak"], fine[st]["uniform_peak"]])
    rows.append(["Saturday 8:00", -sat[3], at(fine["eol"], 14), at(coarse["eol"], 14),
                 at(other["eol"], 14), "-"])
    rows.append(["Monday 8:00", -mon[3], at(fine["eol"], 62), at(coarse["eol"], 62),
                 at(other["eol"], 62), "-"])
    r.table(["added xenon", "one-point", "3-D", "coarse", "coarse, corr. C", "uniform"],
            rows, ["", ".0f", ".0f", ".0f", ".0f", ".0f"])
    r.line("coarse: 4 mesh cells per pitch instead of 8; corr. C: the same with the")
    r.line("corrected graphite constant; uniform: the same atoms spread evenly")
    r.line()
    rows = []
    for st, e in (("eol", 142.0), ("eol", ex), ("eol", 500.0), ("bol", 2083.0)):
        rows.append([st.upper(), e, cw.window(cw.state(st), e / PCM)[1],
                     dead_time(fine[st], e), dead_time(coarse[st], e),
                     dead_time(other[st], e)])
    r.table(["end of dead time", "excess", "one-pt h", "3-D h", "coarse h", "corr. C h"],
            rows, ["", ".0f", ".1f", ".1f", ".1f", ".1f"])
    r.line()
    rho = ex - at(fine["eol"], 14) + sat[4]
    r.kv("k on Saturday 8:00 with the added samarium", 1 / (1 - rho / PCM), ".4f")
    rho = ex - at(fine["eol"], 62) + mon[4]
    r.kv("k on Monday 8:00 with the added samarium", 1 / (1 - rho / PCM), ".4f")
    r.kv("added at the peak, 3-D over one-point, BOL", rows_ratio(fine, "bol"), ".2f")
    r.kv("added at the peak, 3-D over one-point, EOL", rows_ratio(fine, "eol"), ".2f")
    r.kv("the same, corrected graphite, BOL", rows_ratio(other, "bol"), ".2f")
    r.kv("the same, corrected graphite, EOL", rows_ratio(other, "eol"), ".2f")
    r.kv("added at the peak, 3-D over the same atoms evenly, BOL",
         fine["bol"]["peak"] / fine["bol"]["uniform_peak"], ".3f")
    r.kv("the same, corrected graphite",
         other["bol"]["peak"] / other["bol"]["uniform_peak"], ".3f")
    r.kv("k with equilibrium xenon, corrected graphite, BOL", other["bol"]["k"], ".4f")
    r.line()
    r.line("Power and thermal flux at the start of the cycle, over the core mean")
    r.table(["elements", "power", "thermal flux"], places(fine["bol"]),
            ["", ".2f", ".2f"])
    return r


def rows_ratio(fine: dict, st: str) -> float:
    s = cw.state(st)
    return fine[st]["peak"] / (s["worth"] * (s["ratio"] - 1) * PCM)


def main() -> None:
    coarse = {st: run(st, 2) for st in ("bol", "eol")}
    if "coarse" in sys.argv[1:]:
        for st, o in coarse.items():
            print(st, {q: round(float(o[q]), 5) for q in
                       ("k0", "k", "share", "worth", "W", "uniform_eq",
                        "uniform_peak", "peak")})
            print(np.round(o["rows"], 3).tolist())
        return
    other = {st: run(st, 2, True) for st in ("bol", "eol")}
    fine = {st: run(st, 4) for st in ("bol", "eol")}
    write_line(fine["eol"])
    report(fine, coarse, other).save("companion/ch14/expected/l_xe3d.txt")


if __name__ == "__main__":
    main()
