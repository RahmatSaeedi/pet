r"""Lesson f-cut: a hot piece seen through a water column (Chapter 32 constant, Chapter 33 attenuation and buildup).
Co-60 lines are 1.17 and 1.33 MeV; Chapter 33 tabulates 1 and 2 MeV, so both are run and bracket the answer.
Chapter 33's published keys hold the buildup only to 10 mean free paths (its G-P fit is valid to 10); its printed
Monte Carlo table buildup_runs.txt also has 15 mfp.  Beyond 10 mfp the kerma uses three stated extensions: frozen
at the 10 mfp value (a lower bound on the depth), continued at the 7 to 10 mfp slope (estimate), and continued at
the 10 to 15 mfp slope of the printed Monte Carlo values (estimate 15, the best supported)."""
import math

import numpy as np

import common as c
import inventory as inv
import model as m

CUT = c.A("cutting")
GAMMA = c.ho(32, "gammaK.Co-60")
M33 = c.load(33, "model")
X_FIT = 10.0
BR33 = "companion/ch33/expected/buildup_runs.txt"


def gp_params(en):
    return {k: c.ho(33, f"gp.water.{en}.{k}") for k in ("b", "c", "a", "Xk", "d")}


def mu_of(en):
    return c.ho(33, f"attenuation.water.{en}.mu_per_cm_no_coherent")


def b_gp(en, X):
    pr = gp_params(en)
    return float(M33.gp_buildup(np.asarray([X], dtype=float), pr["b"], pr["c"], pr["a"], pr["Xk"], pr["d"])[0])


def slope_tab(en):
    """d ln B / dX between the book's own tabulated values at 7 and 10 mfp."""
    b7 = c.ho(33, f"buildup.water.{en}.at_7mfp")
    b10 = c.ho(33, f"buildup.water.{en}.at_10mfp")
    return math.log(b10 / b7) / 3.0


def b15_mc(en):
    """Monte Carlo buildup at 15 mfp for water, read from the printed table of Chapter 33 (three significant digits)."""
    return float(c.read_row2(BR33, "water", en.replace("MeV", ""))[-1])


def slope_1015(en):
    return math.log(b15_mc(en) / c.ho(33, f"buildup.water.{en}.at_10mfp")) / 5.0


def bfun_for(en, mode):
    """mode 'gp' (fit, valid to 10 mfp), 'frozen' (B fixed at its 10 mfp value beyond), 'slope' (continued)."""
    b10 = b_gp(en, X_FIT)
    s = slope_tab(en) if mode != "slope15" else slope_1015(en)

    def f(X):
        if X <= X_FIT:
            return b_gp(en, X)
        if mode == "frozen":
            return b10
        return b10 * math.exp(s * (X - X_FIT))
    return f


def piece_MBq(t_a):
    return inv.component("grid", t_a)["Co-60"] * CUT["piece_mass_kg"] * 1000.0 / 1e6


def depth(t_a, en, mode):
    return m.depth_for_kerma(CUT["reference_kerma_uGy_h"], GAMMA, piece_MBq(t_a), mu_of(en), bfun_for(en, mode))


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson f-cut: kerma at the worker through a water column")
    r.kv("Gamma Co-60 (Ch 32 gammaK.Co-60)", GAMMA, ".5f", "uGy m2/(MBq h)")
    r.kv("reference rate at the worker (A-1350)", CUT["reference_kerma_uGy_h"], ".1f", "uGy/h")
    r.kv("piece mass, grid steel", CUT["piece_mass_kg"], ".0f", "kg")
    for en in ("1MeV", "2MeV"):
        r.kv(f"mu water {en} no_coherent (Ch 33)", mu_of(en), ".5f", "1/cm")
        r.kv(f"  Monte Carlo B at 15 mfp, Ch 33 printed table", b15_mc(en), ".1f")
        b10 = b_gp(en, X_FIT)
        r.kv(f"  frozen value / Monte Carlo at 15 mfp", b10 / b15_mc(en), ".3f")
        r.kv(f"  7-10 slope continued / Monte Carlo at 15 mfp", b10 * math.exp(slope_tab(en) * 5.0) / b15_mc(en), ".3f")
        r.kv(f"  slope 10 to 15 mfp (printed Monte Carlo)", slope_1015(en), ".4f", "per mfp")
        r.kv(f"B at 10 mfp {en} (G-P fit)", b_gp(en, X_FIT), ".2f")
        r.kv(f"  tabulated 10 mfp (Monte Carlo, Ch 33)", c.ho(33, f"buildup.water.{en}.at_10mfp"), ".2f")
        r.kv(f"  slope d ln B/dX, 7 to 10 mfp", slope_tab(en), ".4f", "per mfp")
        r.kv(f"  depth of 10 mfp", X_FIT / mu_of(en) / 100.0, ".2f", "m")
    r.line()
    r.kv("piece activity at shutdown", piece_MBq(0.0), ".3e", "MBq")
    r.kv("bare piece at 1 m, no water", GAMMA * piece_MBq(0.0), ".3e", "uGy/h")
    r.line()
    rows = []
    for x in CUT["water_depths_m"]:
        row = [x]
        for en in ("1MeV", "2MeV"):
            mu = mu_of(en)
            X = mu * x * 100.0
            row.append(X)
            row.append(m.kerma_behind_water(GAMMA, piece_MBq(0.0), x, mu, bfun_for(en, "frozen")))
        rows.append(row)
    r.table(["depth m", "X 1MeV", "K frozen 1", "X 2MeV", "K frozen 2"], rows, [".1f", ".1f", ".2e", ".1f", ".2e"])
    r.line("K frozen: buildup held at its 10 mfp value beyond 10 mfp, so a lower")
    r.line("bound on K; depths with 'lo' below are lower bounds on the depth")
    r.line()
    rows = []
    for t in c.A("deferral_grid"):
        row = [t, piece_MBq(t)]
        for en in ("1MeV", "2MeV"):
            row.append(depth(t, en, "frozen"))
            row.append(depth(t, en, "slope"))
            row.append(depth(t, en, "slope15"))
        rows.append(row)
    r.table(["T a", "piece MBq", "1MeV lo", "1MeV est", "1MeV e15", "2MeV lo", "2MeV est", "2MeV e15"], rows,
            [".0f", ".3e", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line("lo = frozen (lower bound); est = 7-10 slope; e15 = 10-15 slope; depths in m")
    r.line()
    # width of the bracket from the two extensions, at deferral 0
    for en in ("1MeV", "2MeV"):
        lo, est, e15 = depth(0.0, en, "frozen"), depth(0.0, en, "slope"), depth(0.0, en, "slope15")
        r.kv(f"{en}: estimate / lower bound at 0 a", est / lo, ".4f")
        r.kv(f"{en}: e15 / lower bound at 0 a", e15 / lo, ".4f")
    mu1, mu2 = mu_of("1MeV"), mu_of("2MeV")
    r.kv("depth saved per halving of activity, 1 MeV, no buildup", math.log(2.0) / (mu1 * 100.0), ".3f", "m")
    r.kv("depth saved per halving of activity, 2 MeV, no buildup", math.log(2.0) / (mu2 * 100.0), ".3f", "m")
    c.save(r, "l_cut")
