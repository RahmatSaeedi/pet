"""Lesson j-screen: a quick look before any calculation. G and S = G F_inc of cylinders of
four materials against radius (2200 m/s, scattering closure, return number of l_return.py),
the regime each falls in, and the published one-curve form of resonance self-shielding
(Martinho, Goncalves and Salgado 2003, as reproduced by Sublet et al. 2013) against the
lump integral of this chapter for the 4.9 eV level of gold.

    python companion/ch26/l_screen.py
"""
from __future__ import annotations

import math

import numpy as np

import l_resonance as res
import l_thermal
from common import Report, i6, m6, model, return_number, save, t26, write_csv

LAMBDA_TR_CM = 0.4958  # water transport mean free path (Chapter 7)
RADII_MM = (0.1, 0.25, 0.5, 1.0, 2.0, 5.0)
NAMES = ["Co wire R 0.5 mm", "Cu rod R 1.5 mm", "Lu2O3 pellet, natural Lu", "Lu2O3 pellet, 80 % Lu-176"]
# universal curve: G = (A1 - A2)/(1 + (z/z0)^p) + A2, z = Sigma_tot(E_res) y sqrt(Gamma_g/Gamma),
# y = 1.5 t (foil), 2 R (wire), R (sphere); Sublet et al. 2013, arXiv 1309.7178, eqs. 2 and 3
A1, A2, Z0, PEXP = 1.000, 0.060, 2.70, 0.82


def universal(z: float) -> float:
    return (A1 - A2) / (1.0 + (z / Z0) ** PEXP) + A2


def regime(x: float) -> str:
    return "thin" if x < 0.05 else "thick" if x > 10.0 else "middle"


def window(size: float, shape: str, n: float, lo: float, hi: float) -> float:
    """G of gold in a 1/E flux between two energies."""
    e, cap, tot, _ = res.curves("Au-197", upper=1.0e4)
    thin, shd = model.lump_rate_factor(e, 1.0 / e, cap, tot, n, shape, size, lo, hi)
    return shd / thin


def foil_mc(t_cm: float, n_au: float, n: int, rng, loss: bool, lo: float = 1.0, hi: float = 20.0) -> tuple[float, float]:
    """G of a gold foil in an isotropic 1/E flux by following neutrons through it. loss=False:
    the energy stays (the assumption of the chapter); loss=True: every collision takes the
    energy of an elastic collision with a gold nucleus at rest. Weights: captures expected
    per collision; start energies favour the resonance. Returns (G, standard error)."""
    e, cap, tot, _ = res.curves("Au-197", upper=1.0e4)
    m = (e >= lo) & (e <= hi)
    w = (1.0 / e[m]) * (0.02 + 1.0 - np.exp(-2.0 * n_au * tot[m] * 1e-24 * t_cm))
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(e[m]))])
    area = cdf[-1]
    en = np.interp(rng.random(n), cdf / area, e[m])
    wt = area * (1.0 / en) / np.interp(en, e[m], w)      # flux weight per history
    start, got = wt.copy(), np.zeros(n)
    z, mu, idx = np.zeros(n), np.sqrt(rng.random(n)), np.arange(n)
    awr = 196.97 / 1.00866
    while len(idx):
        st = n_au * np.interp(en, e, tot) * 1e-24
        pc = np.interp(en, e, cap) / np.interp(en, e, tot)
        z = z - np.log(rng.random(len(idx))) / st * mu
        ins = (z > 0.0) & (z < t_cm)
        got[idx[ins]] += wt[ins] * pc[ins]
        wt = wt * (1.0 - pc)
        keep = ins & (wt > 1e-6 * start[idx])
        z, wt, idx, en = z[keep], wt[keep], idx[keep], en[keep]
        if loss:
            c = 2.0 * rng.random(len(idx)) - 1.0         # isotropic in the centre of mass
            en = np.maximum(en * (awr ** 2 + 1.0 + 2.0 * awr * c) / (awr + 1.0) ** 2, res.E_CD)
        mu = 2.0 * rng.random(len(idx)) - 1.0
    # incident current on both sides = flux/2 per cm2; thin captures = flux x N sigma_c t
    thin = n_au * t_cm * float(np.trapezoid(cap[m] / e[m], e[m])) * 1e-24
    return 0.5 * float(got.mean()) / thin, 0.5 * float(got.std()) / math.sqrt(n) / thin


def one_level(size: float, shape: str, n: float) -> dict:
    """G of gold for 1 - 20 eV in a 1/E flux (the 4.9 eV level alone), and the published curve."""
    e, cap, tot, _ = res.curves("Au-197", upper=1.0e4)
    thin, shd = model.lump_rate_factor(e, 1.0 / e, cap, tot, n, shape, size, 1.0, 20.0)
    r = i6.resonances("Au-197")
    e0, j, gn, gg = [x for x in r["rows"] if 4.0 < x[0] < 6.0][0]
    s0 = m6.peak_sigma0(e0, gn, gn + gg, m6.spin_factor(j, r["spin"]), r["awr"])
    y = 1.5 * size if shape == "slab" else 2.0 * size
    root = math.sqrt(gg / (gn + gg))
    z_hot, z_cold = n * float(tot.max()) * 1e-24 * y * root, n * s0 * 1e-24 * y * root
    return dict(g=shd / thin, z_hot=z_hot, z_cold=z_cold, u_hot=universal(z_hot), u_cold=universal(z_cold))


def main() -> None:
    bd = l_thermal.bodies()
    rep = Report()
    rep.line("Cylinders of radius R in water, 2200 m/s: x = Sigma_a 2R, G, S = G F_inc")
    rep.line("regime: thin x < 0.05, thick x > 10, else middle")
    rows, csv = [], []
    for r in RADII_MM:
        row = [r]
        for nm in NAMES:
            v = bd[nm]
            rc = r / 10.0
            x = v["sa"] * 2 * rc
            g = model.g_from_xs("cyl", rc, v["sa"], v["ss"])
            f = model.incident_factor(g * x, return_number(rc))
            row += [x, g, g * f]
            csv.append([r, NAMES.index(nm), x, g, g * f])
        rows.append(row)
    for k in (0, 2):
        rep.table(["R mm"] + [a + b for a in (("Co ", "Cu ") if k == 0 else ("Lu ", "L80 ")) for b in ("x", "G", "S")],
                  [[q[0]] + q[1 + 3 * k:7 + 3 * k] for q in rows], [""] + [".3f"] * 6)
        rep.line()
    for r in RADII_MM:
        rep.line(f"R {r:>4} mm  " + "  ".join(f"{regime(bd[nm]['sa'] * 2 * r / 10.0):>6}" for nm in NAMES)
                 + ("   diffusion usable" if r / 10.0 >= LAMBDA_TR_CM else "   diffusion not valid"))
    rep.line("order: Co, Cu, Lu natural, Lu 80 %; diffusion needs R >= 0.4958 cm")
    rep.line()
    rep.line("Resonance part of gold: this chapter's integral over 1 - 20 eV (38 C) and")
    rep.line("the published one-curve form (read from Sublet et al. 2013)")
    rows = []
    for nm in ("Au foil 25 um", "Au foil 100 um", "Au wire R 0.25 mm"):
        v = bd[nm]
        q = one_level(v["size"], v["shape"], v["n"])
        rows.append([nm, q["g"], q["z_hot"], q["u_hot"], q["z_cold"], q["u_cold"]])
    rep.table(["body", "G here", "z 38 C", "curve", "z 0 K", "curve"], rows, ["", ".3f", ".1f", ".3f", ".1f", ".3f"])
    rep.line("z from the Doppler-broadened peak (38 C) and from the peak at rest (0 K): the")
    rep.line("source does not say which peak it means")
    rep.line()
    rep.line("The same G for other energy limits (1/E flux)")
    rep.table(["body", "4-6 eV", "1-20 eV", "0.5-2000 eV"],
              [[nm] + [window(bd[nm]["size"], "slab", bd[nm]["n"], a, b) for a, b in ((4.0, 6.0), (1.0, 20.0), (0.5, 2000.0))]
               for nm in ("Au foil 25 um", "Au foil 100 um")], ["", ".3f", ".3f", ".3f"])
    rep.line()
    n, runs = 1000000, 12
    rep.line(f"Energy loss in the collisions, 1 - 20 eV, Monte Carlo ({runs} x {n} histories)")
    rows = []
    for nm in ("Au foil 25 um", "Au foil 100 um"):
        v = bd[nm]
        a, b = [[float(x) for x in (lambda q: (q[:, 0].mean(), q[:, 0].std(ddof=1) / math.sqrt(runs)))(np.array(
            [foil_mc(v["size"], v["n"], n, np.random.default_rng(100 * loss + k), loss) for k in range(runs)]))] for loss in (False, True)]
        rows.append([nm, one_level(v["size"], "slab", v["n"])["g"], *a, *b, 100 * (b[0] / a[0] - 1)])
    rep.table(["body", "integral", "no loss", "se", "loss", "se", "change %"], rows, ["", ".4f", ".4f", ".4f", ".4f", ".4f", "+.2f"])
    save(rep, "l_screen")
    write_csv("screen", ["R", "mat", "x", "G", "S"], csv)


if __name__ == "__main__":
    main()
