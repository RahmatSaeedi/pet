"""The puzzle of the chapter and the last page: one and two grams of gold in the flux trap.
Activity = promise x (thermal part: G_th x F_inc + resonance part: G_epi), each factor a
ratio of two averages; the losses added up; the same two grams as two rods apart; and an
independent answer: continuous-energy Monte Carlo of the finite rods (reversed problem).

    python companion/ch26/l_puzzle.py
"""
from __future__ import annotations

import math

import numpy as np

import l_depression as dep
import l_resonance as res
from common import (F_TRAP, NA, Report, atomic_weight, data, density, model, n_density, return_number, save,
                    spectrum, t26, write_csv)

D2, SA2, L2 = dep.D2, dep.SA2, dep.L2
RHO, M_AU = density("Au"), atomic_weight("Au")
N_AU = n_density(RHO, M_AU)
CACHE: dict = {}


def rod(mass_g: float) -> dict:
    """Factors of a gold rod of the puzzle length by the chapter's chain."""
    length = float(t26("puzzle")["length_cm"])
    r = math.sqrt(mass_g / (RHO * math.pi * length))
    v = dict(nuc="Au-197", shape="cyl", size=r, n=N_AU)
    ret = return_number(r)
    q0 = res.body_rates(v, "trap", CACHE)
    q = res.body_rates(v, "trap", CACHE, ret)
    thin = q0["th_thin"] + q0["ep_thin"]
    s = q0["ep_thin"] / thin
    out = dict(m=mass_g, r=r, length=length, ret=ret, thin=thin, s_epi=s,
               g_th=q0["th_shd"] / q0["th_thin"], f_inc=q["th_shd"] / q0["th_shd"], g_epi=q0["ep_shd"] / q0["ep_thin"])
    # losses and result in units of the promise of ONE gram
    out["loss_th"] = mass_g * (1 - s) * (1 - out["g_th"])
    out["loss_epi"] = mass_g * s * (1 - out["g_epi"])
    out["loss_flux"] = mass_g * (1 - s) * out["g_th"] * (1 - out["f_inc"])
    out["got"] = mass_g * ((1 - s) * out["g_th"] * out["f_inc"] + s * out["g_epi"])
    assert abs(mass_g - out["loss_th"] - out["loss_epi"] - out["loss_flux"] - out["got"]) < 1e-9
    return out


def monte_carlo(r: float, height: float, rods, n: int, rng, returns: bool = True) -> dict:
    """Capture per atom over the promise, by the reversed problem: energies drawn from the
    thin capture spectrum, birth uniform in rod 0, walk in the water below 0.5 eV
    (returns=False: no neutron comes back, which leaves self-shielding alone). Runs in
    blocks of half a million."""
    if n > 500000:
        k = n // 500000
        runs = [monte_carlo(r, height, rods, 500000, rng, returns) for _ in range(k)]
        return dict(s=sum(q["s"] for q in runs) / k, se=math.sqrt(sum(q["se"] ** 2 for q in runs)) / k,
                    th=sum(q["th"] for q in runs) / k, epi=sum(q["epi"] for q in runs) / k)
    e, cap, tot, _ = CACHE["Au-197"]
    w = res.flux(e, "trap") * cap
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(e))])
    en = np.interp(rng.random(n), cdf / cdf[-1], e)
    sc = np.interp(en, e, cap)
    st = np.maximum(np.interp(en, e, tot), sc)
    ok = model.mc_born_inside(rods, r, height, N_AU * sc * 1e-24, N_AU * (st - sc) * 1e-24, (en < res.E_CD) & returns, D2, SA2, rng)
    th = en < res.E_CD
    return dict(s=float(ok.mean()), se=float(ok.std() / math.sqrt(n)), th=float(ok[th].mean()), epi=float(ok[~th].mean()))


def real_budget(w: dict, rods, mc: dict, n: int, rng) -> dict:
    """The budget of the real 4 cm rods: self-shielding from a run without returns, the water
    from the difference to the run with returns. Units: the promise of one gram."""
    n_rod = len(rods)
    s_, m = w["s_epi"], w["m"] * n_rod
    # captures of the thermal part without returns: self-shielding alone
    g_th = monte_carlo(w["r"], w["length"], [(0, 0)], n, rng, returns=False)["th"]
    return dict(got=m * ((1 - s_) * mc["th"] + s_ * mc["epi"]), loss_flux=m * (1 - s_) * (g_th - mc["th"]),
                loss_epi=m * s_ * (1 - mc["epi"]), loss_th=m * (1 - s_) * (1 - g_th),
                water_first=m * (1 - s_) * (1 - mc["th"] / g_th), th_second=m * (1 - s_) * (1 - g_th) * mc["th"] / g_th, g_th=g_th, f_inc=mc["th"] / g_th, g_epi=mc["epi"], m=m)


def axis_share(r: float) -> tuple[float, float]:
    """Uncollided flux on the axis of a long gold rod over the incident flux: mean over the
    thermal flux below 0.5 eV, and at the peak of the 4.9 eV resonance."""
    e, _, tot, _ = CACHE["Au-197"]
    w = res.flux(e, "trap")
    m = np.flatnonzero(e < res.E_CD)[::20]
    a = np.array([model.axis_flux(N_AU * tot[i] * 1e-24 * r) for i in m])
    k = (e > 4.0) & (e < 6.0)
    return (float(np.trapezoid(w[m] * a, e[m]) / np.trapezoid(w[m], e[m])),
            model.axis_flux(N_AU * float(tot[k].max()) * 1e-24 * r))


def by_hand(w: dict) -> dict:
    """The line a reader can do: x at 2200 m/s, P = G_th x, F_inc = 1/(1 + P r), long rod."""
    x = N_AU * 98.65e-24 * 2 * w["r"]
    p = w["g_th"] * x
    f = 1.0 / (1.0 + p * w["ret"])
    k = (1 - w["s_epi"]) * w["g_th"] * f + w["s_epi"] * w["g_epi"]
    return dict(x=x, p=p, f=f, k=k)


def results() -> dict:
    c = t26("puzzle")
    one, two = rod(c["masses_g"][0]), rod(c["masses_g"][1])
    # the second gram as a second rod: mutual term of the thermal part (eq-ch26-array)
    d = float(c["spacing_cm"])
    p1 = one["g_th"] * N_AU * 1e-24 * 98.65 * model.mean_v0_over_v(res.T_K) * 2 * one["r"]
    x = model.solve_incident([(0.0, 0.0), (d, 0.0)], one["r"], p1, one["ret"], D2, L2)[0]
    mutual = x * (1 + p1 * one["ret"])
    apart = 2 * ((1 - one["s_epi"]) * one["g_th"] * one["f_inc"] * mutual + one["s_epi"] * one["g_epi"])
    return dict(one=one, two=two, mutual=mutual, apart=apart, p1=p1)


def main() -> None:
    c = t26("puzzle")
    q = results()
    one, two = q["one"], q["two"]
    n_at = NA / M_AU
    lam = math.log(2) / (data.half_life("Au-198", "h") * 3600.0)
    grow = 1 - math.exp(-lam * float(c["t_irr_h"]) * 3600.0)
    unit = n_at * one["thin"] * grow / 1e9                 # GBq promised per gram
    rep = Report()
    phi, f = spectrum("trap")
    rep.line(f"Gold rods, {one['length']:g} cm long, trap mean spectrum: phi_th = {phi:.4e}, f = {f:g}")
    rep.kv("promise: captures per atom per second", one["thin"], ".4e", "1/s")
    rep.kv("promise: Au-198 of one gram after one hour", unit, ".1f", "GBq")
    rep.kv("resonance share of the promise", one["s_epi"], ".4f")
    rep.line()
    rows = [[k, a, b] for k, a, b in (
        ("mass g", one["m"], two["m"]), ("radius mm", 10 * one["r"], 10 * two["r"]),
        ("return number r", one["ret"], two["ret"]), ("G_th", one["g_th"], two["g_th"]),
        ("F_inc", one["f_inc"], two["f_inc"]), ("G_epi", one["g_epi"], two["g_epi"]),
        ("promise", one["m"], two["m"]), ("- thermal self-shielding", one["loss_th"], two["loss_th"]),
        ("- resonance self-shielding", one["loss_epi"], two["loss_epi"]),
        ("- flux around the target", one["loss_flux"], two["loss_flux"]), ("= captured", one["got"], two["got"]),
        ("GBq after one hour", unit * one["got"], unit * two["got"]))]
    rep.table(["", "one gram", "two grams"], rows, ["", ".4f", ".4f"])
    rep.line("lines 'promise' to 'captured' in units of the promise of one gram")
    rep.line()
    rep.line("By hand: x at 2200 m/s, P = G_th x, F_inc = 1/(1 + P r), long rod")
    rep.table(["rod", "x", "G_th", "P", "r", "F_inc", "G_epi", "factor", "GBq"],
              [[f"{w['m']:g} g", h["x"], w["g_th"], h["p"], w["ret"], h["f"], w["g_epi"], h["k"], unit * w["m"] * h["k"]]
               for w, h in ((one, by_hand(one)), (two, by_hand(two)))], [""] + [".3f"] * 7 + [".0f"])
    for w in (one, two):
        a = axis_share(w["r"])
        rep.kv(f"{w['m']:g} g: thermal flux left on the axis", 100 * a[0], ".0f", f"%; 4.9 eV peak {a[1]:.0e}")
    rep.line()
    rep.kv("two grams over one gram", two["got"] / one["got"], ".4f")
    miss = 2 * one["got"] - two["got"]
    rep.kv("missing from twice", miss, ".4f")
    for k in ("loss_th", "loss_epi", "loss_flux"):
        rep.kv("  of it " + k, two[k] - 2 * one[k], ".4f")
        rep.kv("     share of the missing part", 100 * (two[k] - 2 * one[k]) / miss, ".1f", "%")
    rep.line()
    # whole trap
    s_src = dep.trap_calibration(h=0.05)
    f0 = dep.trap_field(s_src, h=0.05)
    from common import active_height_cm, ch10_sigma_eff, lattice_cell_cm
    px, py = lattice_cell_cm()
    vol = px * py * active_height_cm()
    for w in (one, two):
        area = w["m"] * n_at * 98.65e-24 * model.mean_v0_over_v(res.T_K) * w["g_th"] * w["f_inc"]
        rep.kv(f"{w['m']:g} g: absorption per unit flux N sigma G F", area, ".4f", "cm2")
        rep.kv("     loss of the mean flux of the whole trap", 100 * area / vol / ch10_sigma_eff(), ".3f", "%")
    rep.line("     (added absorption over the trap volume, over Sigma_eff of Chapter 10)")
    rep.line()
    rep.line(f"The same two grams as two rods, {c['spacing_cm']} cm apart (centres)")
    rep.kv("mutual factor of the thermal part", q["mutual"], ".4f")
    rep.kv("captured, two rods", q["apart"], ".4f")
    rep.kv("two rods over one rod", q["apart"] / one["got"], ".4f")
    rep.line()
    n = int(c["histories"])
    rng = np.random.default_rng(int(c["seed"]))
    rep.line(f"Monte Carlo, reversed problem, {n} histories (long rods: a third)")
    rows, mc = [], {}
    d = float(c["spacing_cm"])
    for nm, w, h, rods in (("1 g, long rod", one, math.inf, [(0, 0)]), ("2 g, long rod", two, math.inf, [(0, 0)]),
                           ("1 g, 4 cm", one, one["length"], [(0, 0)]), ("2 g, 4 cm", two, one["length"], [(0, 0)]),
                           ("2 x 1 g, 4 cm", one, one["length"], [(0, 0), (d, 0)])):
        r_ = monte_carlo(w["r"], h, rods, n if math.isfinite(h) else n // 3, rng)
        mc[nm] = r_
        chain = (w["got"] / w["m"]) if len(rods) == 1 else q["apart"] / 2
        rows.append([nm, chain, r_["s"], r_["se"], 100 * (r_["s"] / chain - 1)])
    rep.table(["case", "chain", "MC", "se", "MC/chain %"], rows, ["", ".4f", ".4f", ".4f", "+.1f"])
    a, b, t = mc["1 g, 4 cm"]["s"], mc["2 g, 4 cm"]["s"], mc["2 x 1 g, 4 cm"]["s"]
    rep.kv("one gram, 4 cm rod, after one hour", unit * a, ".1f", "GBq")
    rep.kv("two grams, 4 cm rod, after one hour", unit * 2 * b, ".1f", "GBq")
    rep.kv("two rods of one gram, after one hour", unit * 2 * t, ".1f", "GBq")
    rep.kv("ratio two grams / one gram, 4 cm rods", 2 * b / a, ".4f")
    rep.kv("ratio two rods / one rod, 4 cm rods", 2 * t / a, ".4f")
    rep.line("both routes: same data, spectrum and water constants; the chain uses closures")
    rep.line("and the return table, the Monte Carlo histories and (4 cm rows) the real ends")
    rep.line()
    rep.line("Budget of the real rods, 4 cm long (Monte Carlo; the numbers of the last page)")
    real = [real_budget(w, rods, mc[nm], n, rng) for nm, w, rods in (
        ("1 g, 4 cm", one, [(0, 0)]), ("2 g, 4 cm", two, [(0, 0)]), ("2 x 1 g, 4 cm", one, [(0, 0), (d, 0)]))]
    rep.table(["", "one gram", "two grams", "two rods"],
              [[t_] + [b_[k] for b_ in real] for t_, k in (
                  ("promise", "m"), ("- thermal self-shielding", "loss_th"), ("- resonance self-shielding", "loss_epi"),
                  ("- flux around the target", "loss_flux"), ("= captured", "got"), ("G_th", "g_th"), ("G_epi", "g_epi"))]
              + [["GBq after one hour"] + [unit * b_["got"] for b_ in real]], ["", ".4f", ".4f", ".4f"])
    miss = 2 * real[0]["got"] - real[1]["got"]
    rep.kv("missing from twice, 4 cm rods", miss, ".4f", f"= {unit * miss:.1f} GBq")
    for k in ("loss_th", "loss_epi", "loss_flux"):
        x_ = real[1][k] - 2 * real[0][k]
        rep.kv("  of it " + k, x_, ".4f", f"= {unit * x_:.1f} GBq, {100 * x_ / miss:.0f} %")
    rep.line("order: self-shielding first, then the water. The other order, water first:")
    for k, k1 in (("water_first", "loss_flux"), ("th_second", "loss_th"), ("loss_epi", "loss_epi")):
        x_ = real[1][k] - 2 * real[0][k]
        rep.kv("  of it " + k1, x_, ".4f", f"= {unit * x_:.1f} GBq, {100 * x_ / miss:.0f} %")
    rep.line()
    gap = 2 * real[0]["got"] - real[2]["got"]
    rep.kv("two rods against twice one rod", gap, ".4f", f"= {unit * gap:.1f} GBq")
    rep.kv("  of it the shadow in the water", real[2]["loss_flux"] - 2 * real[0]["loss_flux"], ".4f",
           f"= {unit * (real[2]['loss_flux'] - 2 * real[0]['loss_flux']):.1f} GBq")
    rep.kv("  of it resonance neutrons of the neighbour", real[2]["loss_epi"] - 2 * real[0]["loss_epi"], ".4f",
           f"= {unit * (real[2]['loss_epi'] - 2 * real[0]['loss_epi']):.1f} GBq")
    rep.kv("  statistical error of the difference", 2 * math.hypot(mc["2 x 1 g, 4 cm"]["se"], mc["1 g, 4 cm"]["se"]), ".4f",
           f"= {unit * 2 * math.hypot(mc['2 x 1 g, 4 cm']['se'], mc['1 g, 4 cm']['se']):.1f} GBq")
    save(rep, "l_puzzle")
    write_csv("puzzle", ["case", "got", "flux", "epi", "th"],
              [[i, w["got"], w["loss_flux"], w["loss_epi"], w["loss_th"]] for i, w in enumerate(real)])


if __name__ == "__main__":
    main()
