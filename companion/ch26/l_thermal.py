"""Lessons sec-ch26-d-picture ... -d-oneovv: thermal self-shielding of a foil,
a wire and a pellet. Mean chord (eq-ch26-chord), first-collision probability
of a slab (eq-ch26-slab), sphere and cylinder, the rational approximation,
scattering and the flat-source closure (eq-ch26-pabs), the Maxwellian
average of a 1/v absorber (eq-ch26-gmax).

    python companion/ch26/l_thermal.py
"""
import math

import numpy as np

from scipy.special import expn

from common import (Report, atomic_weight, data, density, element_xs, lu_pellet_n176, lu_pellet_xs, model,
                    n_density, save, sigma, t26, write_csv, LU176_NATURAL)
from common import NA, BARN


def bodies():
    """The chapter's teaching bodies: name -> dict(shape, size, n, sa, ss); Sigma_a and
    Sigma_s are summed over EVERY absorber of the body (Cu: both isotopes; Lu2O3: Lu-176,
    Lu-175 and O)."""
    b = t26("bodies")
    out = {}
    n_au = n_density(density("Au"), atomic_weight("Au"))
    n_co = n_density(density("Co"), atomic_weight("Co"))
    rho_cu = float(data.nuclear()["data_ch23"]["materials"]["Cu"]["density"]["value"])
    n_cu = n_density(rho_cu, atomic_weight("Cu"), 1.0, 0.6915)
    for um in b["au_foil_um"]:
        out[f"Au foil {um:.0f} um"] = dict(shape="slab", size=um * 1e-4, n=n_au, nuc="Au-197")
    out["Au wire R 0.25 mm"] = dict(shape="cyl", size=b["au_wire_radius_cm"], n=n_au, nuc="Au-197")
    out["Co wire R 0.5 mm"] = dict(shape="cyl", size=b["co_wire_radius_cm"], n=n_co, nuc="Co-59")
    out["Cu rod R 1.5 mm"] = dict(shape="cyl", size=b["cu_wire_radius_cm"], n=n_cu, nuc="Cu-63",
                                  n_all=n_density(rho_cu, atomic_weight("Cu")))
    r = b["lu_pellet_radius_cm"]
    for nm, en in (("Lu2O3 pellet, natural Lu", LU176_NATURAL), ("Lu2O3 pellet, 80 % Lu-176", None)):
        lx = lu_pellet_xs(en)      # Sigma_a, Sigma_s of EVERY absorber: Lu-176, Lu-175 and O
        out[nm] = dict(shape="cyl", size=r, n=lx["n176"], nuc="Lu-176", sa=lx["sa"], ss=lx["ss"],
                       bg_a0=lx["bg_a0"], bg_s=lx["bg_s"], share_other=lx["share_other"])
    for v in out.values():
        if "sa" not in v:          # single-nuclide bodies; the Lu pellets are built above
            v["sa"] = v["n"] * sigma(v["nuc"], "sigma_a") * BARN
            v["ss"] = v["n"] * sigma(v["nuc"], "sigma_s_bound") * BARN
        if v["nuc"] == "Cu-63":      # natural copper: both isotopes absorb
            v["sa"] = v["n_all"] * element_xs("Cu", "sigma_a") * BARN
            v["ss"] = v["n_all"] * element_xs("Cu", "sigma_s_bound") * BARN
        v["l"] = model.mean_chord(v["shape"], v["size"])
    return out


def main() -> None:
    bd = bodies()
    # ---------------------------------------------------------------- picture
    rep = Report()
    rep.line("Mean chord l = 4V/S and the optical thickness x = Sigma_a l")
    rep.line("(2200 m/s absorption cross section summed over every absorber of the body)")
    rows = []
    for nm, v in bd.items():
        rows.append([nm, v["shape"], v["size"] * 1e4 if v["shape"] == "slab" else v["size"] * 10,
                     v["l"] * 10, v["sa"], v["sa"] * v["l"]])
    rep.table(["body", "shape", "size", "l mm", "Sigma_a/cm", "x"], rows,
              ["", "", ".3g", ".3f", ".4g", ".4g"])
    rep.line("size: um for a slab (thickness), 0.1 mm for the radius otherwise")
    # chord check by Monte Carlo (Cauchy): sphere radius 1
    rng = np.random.default_rng(26)
    n = 400000
    # isotropic uniform chords of a unit sphere: random line through the ball
    b_imp = np.sqrt(rng.random(n))                       # impact parameter, area-uniform
    chord = 2.0 * np.sqrt(1.0 - b_imp ** 2)
    rep.line()
    rep.kv("sphere R=1: mean chord (400000 lines)", chord.mean(), ".4f")
    rep.kv("4V/S = 4R/3", 4.0 / 3.0, ".4f")
    save(rep, "l_picture")

    # ---------------------------------------------------------------- slab
    rep = Report()
    au = bd["Au foil 25 um"]
    rep.line("Gold foil: G = (1 - 2 E3(tau)) / (2 tau), tau = Sigma_a t")
    rep.kv("N(Au) = rho N_A / M", au["n"], ".4e", "1/cm3")
    rep.kv("Sigma_a = N sigma_a (98.65 b)", au["sa"], ".4f", "1/cm")
    rows = []
    for um in (5, 25, 50, 100, 250, 1000, 5000):
        tau = au["sa"] * um * 1e-4
        g = float((1 - 2 * expn(3, tau)) / (2 * tau))
        thin = 1.0 - tau / 2.0 * (math.log(1.0 / tau) + 1.5 - 0.5772156649)
        rows.append([um, tau, g, thin, 1.0 / (2 * tau)])
    rep.table(["t um", "tau", "G", "thin form", "1/(2 tau)"], rows, [".0f", ".4e", ".5f", ".5f", ".5f"])
    rep.line("thin form: 1 - (tau/2)(ln(1/tau) + 3/2 - gamma_E), small tau only")
    rep.line("thick: G -> 1/(2 tau)")
    rep.line()
    # Chapter 18 is read by name, not typed. Same closed form and same Sigma_a:
    # this is a RE-IMPLEMENTATION check (two codes, one formula), not an independent one.
    from homayoun.chapters import load
    g18 = load(18, "model").g_thermal_slab(au["sa"] * 25e-4)
    rep.kv("Chapter 18 (pure Au 25 um): G_th, called from its program", g18, ".5f")
    rep.kv("this program, same inputs (same closed form: not independent)", model.g_from_xs("slab", 25e-4, au["sa"], 0.0), ".5f")
    write_csv("slab", ["tau", "G"], [[x, float((1 - 2 * expn(3, x)) / (2 * x))]
                                     for x in np.logspace(-3, 2, 60)])
    save(rep, "l_slab")

    # ---------------------------------------------------------------- chord
    rep = Report()
    rep.line("Pure absorber: G = P_c / x for three shapes, x = Sigma_a l")
    rows = []
    for x in (0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0):
        row = [x]
        for shp, size in (("slab", 1.0), ("cyl", 1.0), ("sphere", 1.0)):
            l = model.mean_chord(shp, size)
            sa = x / l
            row.append(model.g_from_xs(shp, size, sa, 0.0))
        row.append(1.0 / (1.0 + x))
        rows.append(row)
    rep.table(["x", "slab", "cylinder", "sphere", "1/(1+x)"], rows, [".2f", ".5f", ".5f", ".5f", ".5f"])
    rep.line("1/(1+x): rational (Wigner) approximation G = 1/(1 + x)")
    rep.line()
    rep.line("Error of the rational form 1/(1+x), % of the EXACT G")

    def g_x(shp: str, x: float) -> float:
        return model.g_from_xs(shp, 1.0, x / model.mean_chord(shp, 1.0), 0.0)

    def err(shp: str, x: float) -> float:
        return 100.0 * (1.0 / (1.0 + x) / g_x(shp, x) - 1.0)

    xs = np.logspace(-2, 2, 161)
    rows = []
    for shp in ("slab", "cyl", "sphere"):
        d = np.array([err(shp, x) for x in xs])
        k, m = int(np.argmin(d)), int(np.argmax(d))
        rows.append([shp, d[k], xs[k], err(shp, 1.0), err(shp, 1.9), err(shp, 3.0), err(shp, 10.0), max(d[m], 0.0)])
    rep.table(["shape", "worst", "at x", "x=1", "x=1.9", "x=3", "x=10", "highest"], rows,
              ["", "+.1f", ".2f", "+.1f", "+.1f", "+.1f", "+.1f", "+.1f"])
    lo, hi = 0.05, 0.5                                   # the slab: zero of the error
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if err("slab", mid) > 0.0 else (lo, mid)
    rep.kv("slab: below this x the form is too HIGH", lo, ".3f")
    sp = np.array([g_x("sphere", x) / g_x("slab", x) - 1.0 for x in xs])
    rep.kv("largest spread between shapes (base: slab)", 100 * sp.max(), ".1f", f"% at x = {xs[int(np.argmax(sp))]:.2f}")
    write_csv("chord", ["x", "slab", "cyl", "sphere", "rational"],
              [[x] + [model.g_from_xs(s, 1.0, x / model.mean_chord(s, 1.0), 0.0) for s in ("slab", "cyl", "sphere")]
               + [1 / (1 + x)] for x in np.logspace(-2, 2, 60)])
    rep.line()
    co = bd["Co wire R 0.5 mm"]
    x = co["sa"] * co["l"]
    rep.line("Cobalt wire R = 0.5 mm, hand check")
    rep.kv("Sigma_a", co["sa"], ".4f", "1/cm")
    rep.kv("l = 2R", co["l"], ".3f", "cm")
    rep.kv("x = Sigma_a l", x, ".4f")
    rep.kv("rational 1/(1+x)", 1 / (1 + x), ".4f")
    rep.kv("exact cylinder, pure absorber", model.g_from_xs("cyl", co["size"], co["sa"], 0.0), ".4f")
    save(rep, "l_chord")

    # ---------------------------------------------------------------- scatter
    rep = Report()
    n_mc = int(t26("bodies")["mc_n"])
    rep.line(f"Closure vs Monte Carlo ({n_mc} histories, seed 26): G of a body")
    rep.line("with Sigma_a, Sigma_s in an isotropic incident flux; R or t = 1 cm")
    rows = []
    for shp in ("slab", "cyl", "sphere"):
        for sa, ss in ((0.5, 0.0), (0.5, 0.1), (0.5, 0.5), (0.5, 2.0), (2.0, 0.2), (2.0, 2.0), (2.0, 8.0)):
            gc = model.g_from_xs(shp, 1.0, sa, ss)
            gm, se = model.g_mc(shp, 1.0, sa, ss, n=n_mc, seed=26)
            rows.append([shp, sa, ss, ss / (sa + ss), gc, gm, se, 100 * (gc - gm) / gm])
    rep.table(["shape", "Sa", "Ss", "c_s", "closure", "MC", "se", "err %"], rows,
              ["", ".1f", ".1f", ".3f", ".4f", ".4f", ".4f", "+.1f"])
    rep.line("err = (closure - MC)/MC; the closure is a flat re-emission rule")
    rep.line()
    rep.line("Effect of scattering on the teaching bodies (closure)")
    rows = []
    for nm in ("Au foil 100 um", "Co wire R 0.5 mm", "Cu rod R 1.5 mm", "Lu2O3 pellet, 80 % Lu-176"):
        v = bd[nm]
        g0 = model.g_from_xs(v["shape"], v["size"], v["sa"], 0.0)
        g1 = model.g_from_xs(v["shape"], v["size"], v["sa"], v["ss"])
        rows.append([nm, v["ss"] / (v["sa"] + v["ss"]), g0, g1, 100 * (g1 - g0) / g0])
    rep.table(["body", "c_s", "G (Ss=0)", "G (with)", "change %"], rows, ["", ".3f", ".4f", ".4f", "+.2f"])
    save(rep, "l_scatter")

    # ---------------------------------------------------------------- maxwell
    rep = Report()
    rep.line("1/v absorber in a Maxwellian: <v0/v> and G averaged over n(v)")
    for tk in (293.6, 311.15):
        rep.kv(f"<v0/v> at T = {tk} K", model.mean_v0_over_v(tk), ".5f")
    rep.line("(2/sqrt(pi) sqrt(T0/T); T0 = 293.5812 K from k T0 = m v0^2 / 2)")
    rep.line()
    rows = []
    for nm in ("Au foil 25 um", "Au foil 100 um", "Co wire R 0.5 mm", "Cu rod R 1.5 mm"):
        v = bd[nm]
        g0 = model.g_from_xs(v["shape"], v["size"], v["sa"], v["ss"])
        gm = model.g_thermal_maxwell(v["shape"], v["size"], v["sa"], v["ss"], 311.15)
        lin = 1.0 - model.mean_v0_over_v(311.15) * (1.0 - g0)
        rows.append([nm, v["sa"] * v["l"], g0, gm, lin, 100 * (gm - g0) / g0])
    rep.table(["body", "x(2200)", "G(2200)", "G Maxwell", "linear", "change %"], rows,
              ["", ".4f", ".5f", ".5f", ".5f", "+.2f"])
    rep.line("G(2200): Sigma_a at 2200 m/s only; linear: 1 - <v0/v>(1 - G(2200))")
    rep.line("Maxwellian at 38 C (311.15 K); scattering by the closure")
    save(rep, "l_maxwell")


if __name__ == "__main__":
    main()
