"""Lesson 13b / WE 33-5: skyshine.  Single-scatter integral against the
first-collision tally of the Monte Carlo (same model, exact vs truncated),
then the full multiple-scatter Monte Carlo, then an empirical fit."""
import math

import numpy as np

import common as C
import model_adv as A
import wall_runs as W
from common import m


# [start: solve]
N_HIST = 200000


def run(n_hist=N_HIST):
    s = C.reg("skyshine")
    air = m.make_medium("air")
    d = s["distances_m"]
    single = A.skyshine_single(air, s["energy_MeV"], d)
    first = A.skyshine_nee(air, s["energy_MeV"], d, n_hist=n_hist, r_kill_mfp=6.0, max_coll=1)
    c = W.load()["sky"]["unbounded air"]            # all collisions: the long cached runs
    full = {"resp": np.array([c[f"R{x:.0f}"] for x in d]), "se": np.array([c[f"se_R{x:.0f}"] for x in d])}
    return d, single, first, full


def fit(d, full):
    """Empirical form  R(d) = K exp(-d/lam) / d  (log-linear fit of d R)."""
    d = np.asarray(d, dtype=float)
    y = np.log(d * np.asarray(full["resp"]))
    slope, icpt = np.polyfit(d, y, 1)
    return math.exp(icpt), -1.0 / slope
# [end: solve]


def one_height(d_m=100.0, h_m=0.0):
    """The integrand of the single-scatter integral at one height, factor by
    factor: E', p_KN, beam left, way to the detector, response, product."""
    s = C.reg("skyshine")
    air, E0 = m.make_medium("air"), s["energy_MeV"]
    d, h = d_m * 100, h_m * 100
    ell = math.hypot(d, h)
    ct = -h / ell
    Ep = E0 / (1 + E0 / m.ME_C2 * (1 - ct))
    muc = float(air.mu(E0, "incoh"))
    p = float(m.kn_pdf_solid_angle(np.array([E0]), np.array([ct]))[0])
    up, out = math.exp(-float(air.mu(E0)) * h), math.exp(-float(air.mu(Ep)) * ell)
    k = float(m.air_kerma_response(Ep))
    return {"Ep": Ep, "muc": muc, "p": p, "up": up, "out": out, "k": k, "ell": ell,
            "f": muc * up * p * out / ell ** 2 * k}


def ground():
    """(distance, unbounded air, se, ground that absorbs all, se), cached runs."""
    d = W.load()["sky"]
    a, g = d["unbounded air"], d["absorbing ground"]
    return [(x, a[f"R{x}"], a[f"se_R{x}"] / a[f"R{x}"], g[f"R{x}"], g[f"se_R{x}"] / g[f"R{x}"]) for x in (100, 200, 300, 500)]


def main():
    r = C.Report()
    s = C.reg("skyshine")
    d, single, first, full = run()
    r.line("Skyshine, 1 MeV vertical beam in unbounded air, per source photon")
    r.line("  response = air-kerma response (MeV cm2/g per cm2)")
    r.line(f"Histories: {N_HIST} for the first collision, "
           f"{W.load()['sky']['unbounded air']['runs']} runs of 1000000 for all;")
    r.line("se = relative standard error of the tally itself")
    rows = [[dd, a, b, bs / b, (b - a) / a, e, es / e, e / b]
            for dd, a, b, bs, e, es in
            zip(d, single, first["resp"], first["se"], full["resp"], full["se"])]
    r.table(["d m", "single", "1st coll", "se 1st", "1st/sgl-1", "full MC",
             "se full", "full/1st"],
            rows, [".0f", ".3e", ".3e", ".4f", "+.4f", ".3e", ".3f", ".2f"])
    K, lam = fit(d, full)
    r.line()
    r.line(f"Fit  R = K exp(-d/lam)/d:  K = {K:.3e}, lam = {lam:.0f} m")
    k = float(m.air_kerma_response(s["energy_MeV"]))
    rows = []
    for dd, rr in zip(d, full["resp"]):
        rows.append((dd, rr * s["rate_per_s"] * m.GY_PER_MEV_CM2_G * 3600.0 * 1e6))
    r.line("Dose rate for 1e10 photons/s straight up (unbounded air, no ground)")
    r.table(["d m", "uGy/h"], [list(x) for x in rows], [".0f", ".3e"])
    r.line()
    r.line("The single-scatter integrand at height 0 and distance 100 m")
    v = one_height()
    r.line(f"  E' {v['Ep']:.4f} MeV, mu_c {v['muc']:.3e} /cm, p_KN {v['p']:.4f} /sr,")
    r.line(f"  exp(-mu' l) {v['out']:.4f}, 1/l2 {1 / v['ell'] ** 2:.1e}, k(E') {v['k']:.5f}")
    r.line(f"  product {v['f']:.3e} per cm of beam; integral / product = {single[0] / v['f'] / 100:.0f} m")
    r.line()
    r.line("A ground that absorbs every photon (cached runs, group sky)")
    r.table(["d m", "no ground", "rel se", "absorbing", "rel se", "change"],
            [[x, a, sa, g, sg, g / a - 1] for x, a, sa, g, sg in ground()],
            ["d", ".3e", ".3f", ".3e", ".3f", "+.0%"])
    r.save("companion/ch33/expected/l_sky.txt")


if __name__ == "__main__":
    main()
