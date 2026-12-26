"""WE 16-5 (N/M): Monte Carlo flux tally in the flux-trap position of the
1-D core row (A-302) and its relative error; lesson 16-i-keff (k
estimators, generation correlation).

The row is trap water | fuel | water reflector, reflective at the trap
centre and vacuum outside, with the EIR fresh two-group constants written
in transport form (Sigma_t = 1/(3D), transverse leakage as absorption,
isotropic scattering). Analog run (A-303 mc_core) and an implicit-capture
run (A-315). Outputs we5_trap.txt and l_keff.txt.
"""
from __future__ import annotations

import math

import numpy as np

from common import core_regions, core_spec, load, model, reg, two_group_mg
from homayoun.report import Report

CELL = 1.0125                      # cm: four cells across the half trap


def row_geom():
    s = core_spec()
    regs = core_regions()
    mats = [two_group_mg(m, s["bperp2"]) for m, _ in regs]
    widths = [s["trap_half"], s["fuel"], s["refl"]]
    return model.slab_geom([(mats[i], widths[i], int(round(widths[i] / CELL)))
                            for i in range(3)], "reflect", "vacuum")


def fd_reference():
    """Fine-mesh diffusion of the same row (Chapter 10 solver)."""
    s = core_spec()
    m10 = load(10, "model")
    sol = m10.fd_solve([(m, w) for m, w in core_regions()], h=0.05, bz2=s["bperp2"])
    trap = sol.region == 0
    fuel = sol.region == 1
    first = sol.x < CELL
    return {"k": sol.k, "trap_fuel": sol.average(sol.phi2, trap) / sol.average(sol.phi2, fuel),
            "first_fuel": sol.average(sol.phi2, first) / sol.average(sol.phi2, fuel)}


# [start: solve]
def tallies(res, geom):
    """Per-generation thermal (G2) tallies: trap average, first trap cell,
    fuel average; each generation's values are one sample."""
    h = geom.widths()
    reg_of = np.array([0] * 4 + [1] * 16 + [2] * 24)
    f2 = res.flux[:, :, 1]                          # (generations, cells)
    trap = (f2[:, reg_of == 0] * h[reg_of == 0]).sum(1) / h[reg_of == 0].sum()
    fuel = (f2[:, reg_of == 1] * h[reg_of == 1]).sum(1) / h[reg_of == 1].sum()
    first = f2[:, 0]
    return {"trap": trap, "fuel": fuel, "first": first, "ratio": trap / fuel}


def mean_r(v):
    m, s = model.batch_mean(v)
    return m, s, s / m
# [end: solve]


def lag1(v):
    v = np.asarray(v, float)
    return float(np.corrcoef(v[:-1], v[1:])[0, 1])


def main():
    geom = row_geom()
    n, inact, act, seed = reg("ch16.mc_core")
    res = model.run_k(geom, n, inact, act, seed)
    t = tallies(res, geom)
    ref = fd_reference()
    ni, ii, ai, si = reg("ch16.mc_core_implicit")
    res_i = model.run_k(geom, ni, ii, ai, si, implicit=True)
    ti = tallies(res_i, geom)

    r = Report()
    r.line("WE 16-5: thermal flux tally in the trap of the 1-D core row")
    r.kv("histories x active (inactive)", f"{n} x {act} ({inact})")
    r.kv("cells: trap / fuel / reflector", "4 / 16 / 24 of 1.0125 cm")
    k, sk = model.batch_mean(res.k_coll)
    r.kv("k (collision estimator)", f"{k:.5f} +- {sk:.5f}")
    r.kv("k diffusion, same data (h 0.05)", ref["k"], ".5f")
    r.line()
    r.line("Thermal flux per source neutron (track length), analog run")
    rows = []
    for key, name in (("trap", "trap average"), ("first", "first trap cell"),
                      ("fuel", "fuel average"), ("ratio", "trap / fuel")):
        m, s, R = mean_r(t[key])
        rows.append([name, m, s, R])
    r.table(["tally", "mean", "sd of mean", "R"], rows, ["s", ".5f", ".2e", ".2e"])
    r.kv("diffusion trap/fuel (same data)", ref["trap_fuel"], ".4f")
    r.kv("diffusion first cell/fuel", ref["first_fuel"], ".4f")
    Rt = mean_r(t["trap"])[2]
    Rf = mean_r(t["first"])[2]
    r.kv("R(first cell)/R(trap), sqrt(4) = 2", Rf / Rt, ".3f")
    cost = res.events / 1e6
    cost_i = res_i.events / 1e6
    Ri = mean_r(ti["trap"])[2]
    r.line()
    ca = cost * act / (inact + act)          # active generations only
    cia = cost_i * ai / (ii + ai)
    r.table(["run", "histories", "events/hist", "R trap", "FOM all", "FOM active"],
            [["analog", n * act, res.events / (n * (inact + act)), Rt,
              model.fom(Rt, cost), model.fom(Rt, ca)],
             ["implicit", ni * ai, res_i.events / (ni * (ii + ai)), Ri,
              model.fom(Ri, cost_i), model.fom(Ri, cia)]],
            ["s", "d", ".1f", ".2e", ".3e", ".3e"])
    r.line("FOM = 1/(R^2 T), T = events in millions; 'all' counts inactive")
    r.line("generations too, 'active' only the active ones")
    hist_needed = (0.01 / Rt) ** -2 * n * act
    r.kv("histories for R = 1 % (analog)", hist_needed, ".2e")
    r.save("companion/ch16/expected/we5_trap.txt")

    # ---------------------------------------------- k estimators, correlation
    q = Report()
    q.line("k estimators of the analog core-row run and generation correlation")
    rows = []
    for name, v in (("collision", res.k_coll), ("track length", res.k_track),
                    ("absorption", res.k_abs)):
        m, s = model.batch_mean(v)
        rows.append([name, m, s])
    q.table(["estimator", "k", "sd of mean"], rows, ["s", ".5f", ".5f"])
    c = np.corrcoef(np.vstack([res.k_coll, res.k_track, res.k_abs]))
    q.kv("correlation coll-track", c[0, 1], ".3f")
    q.kv("correlation coll-abs", c[0, 2], ".3f")
    q.kv("correlation track-abs", c[1, 2], ".3f")
    q.kv("diffusion k (same data)", ref["k"], ".5f")
    rk = lag1(res.k_coll)
    rt = lag1(t["trap"])
    q.kv("lag-1 correlation of generation k", rk, "+.3f")
    q.kv("lag-1 correlation of trap flux", rt, "+.3f")
    for name, rr, v in (("k", rk, res.k_coll), ("trap flux", rt, t["trap"])):
        fac = math.sqrt((1 + rr) / (1 - rr)) if rr > 0 else 1.0
        q.kv(f"sd underestimate factor, {name}", fac, ".3f")
    # batches of 10 generations: the batch-means check
    tb = t["trap"].reshape(-1, 10).mean(axis=1)
    s_gen = model.batch_mean(t["trap"])[1]
    s_bat = model.batch_mean(tb)[1]
    q.kv("sd trap, generations as samples", s_gen, ".3e")
    q.kv("sd trap, 20 batches of 10", s_bat, ".3e")
    q.kv("ratio", s_bat / s_gen, ".3f")
    q.save("companion/ch16/expected/l_keff.txt")


if __name__ == "__main__":
    main()
