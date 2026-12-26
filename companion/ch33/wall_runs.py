"""The longer Monte Carlo runs of Chapter 33 on real walls (a cache).

    python companion/ch33/wall_runs.py            report the cached results
    python companion/ch33/wall_runs.py --refresh  run them again (some minutes)
    python companion/ch33/wall_runs.py --only=slab,duct   run some groups again

Every group is a list of independent runs with their own fixed seeds; the mean
and the standard error come from the spread of the runs.  Cache:
expected/wall_runs.json.  Groups:
  puzzle   77 cm concrete, 1 MeV, wide parallel beam (opening scene)
  slab     wide beam behind a finite wall, four materials, 1 MeV
  layers   2 cm lead and 20 cm concrete in both orders, 0.511 MeV, plane beam
           and point source (the arrangement of WE 33-1)
  slant    the same wall, the beam at 45 and 60 degrees to the normal
  leadwall lead of 1, 2, 5 and 10 mean free paths, longer runs, for the slab
           table of NUREG/CR-5740
  sky      skyshine in unbounded air and with a ground that absorbs everything
  duct     bent duct: wall albedos of the lit patches, whole transport
  tissue   point source in concrete, 1 MeV: air response against water response,
           and the same with less hydrogen (lesson d2, comparison with Berger)
  nbs      point source, the concrete of NUREG/CR-5740 against ours (lesson d)
  nee      point detector inside the medium against the shell tally (lesson h-vr)
  deep     point source at 12 to 15 mean free paths (lesson d5)
  window   one-speed slab with the weight window at three slopes (lesson h-vr)
"""
from __future__ import annotations

import json
import math
import multiprocessing as mp
import os
import sys

import numpy as np

import common as C
from common import m
import model_adv as A
import model_duct as D
import model_layers as L

JSON = os.path.join(C.ROOT, "companion", "ch33", "expected", "wall_runs.json")
E511 = 0.511


def water_response(E):
    return np.asarray(E, dtype=float) * m.mu_en_rho("water", E)


def concrete(h=None):
    c = m.nist_compound("concrete")
    f = {m.Z_SYMBOL[z]: w for z, w in c["mass_fraction_by_Z"].items()}
    if h is not None:
        k = (1.0 - h) / (1.0 - f["H"])
        f = {s: (h if s == "H" else w * k) for s, w in f.items()}
    return m.Medium("concrete", f, c["density_g_cm3"])


def nbs_concrete():
    """The concrete of the published buildup tables (NUREG/CR-5740, Table 6)."""
    return m.Medium("concrete", dict(m.xs_data()["nureg5740"]["nbs_concrete"]), 2.3)


def jobs():
    s = C.reg("point_kernel")
    pb, co = s["lead_cm"], s["concrete_cm"]
    du = C.reg("duct")
    g = (du["leg1_m"] * 100.0, du["leg2_m"] * 100.0, float(du["section_cm"]))
    out = []

    def add(group, case, kind, n_runs, **kw):
        for i in range(n_runs):
            out.append((group, case, kind, dict(kw, seed=3300 + 17 * i)))
    add("puzzle", "concrete 77 cm", "plane", 16, layers=[("concrete", 77.0)], E0=1.0, n_hist=600000, kappa=0.45)
    for med in ("water", "concrete", "iron", "lead"):
        mu = float(m.make_medium(med).mu(1.0))
        for x, k in ((1, 0.2), (2, 0.3), (4, 0.4), (7, 0.4), (10, 0.45)):
            add("slab", f"{med} {x}", "plane", 8, layers=[(med, x / mu)], E0=1.0, n_hist=200000, kappa=k)
    for med, deg, k in (("concrete", 45, 0.5), ("concrete", 60, 0.6), ("lead", 60, 0.9)):
        add("slant", f"{med} 4, {deg} deg", "plane", 8, layers=[(med, 4.0 / float(m.make_medium(med).mu(1.0)))],
            E0=1.0, n_hist=400000, kappa=k, cos0=math.cos(math.radians(deg)))
    for x, n, h in ((1, 8, 200000), (2, 8, 200000), (5, 16, 1000000), (10, 24, 2000000)):
        add("leadwall", f"lead {x}", "plane", n, layers=[("lead", x / float(m.make_medium("lead").mu(1.0)))],
            E0=1.0, n_hist=h, kappa=0.45)
    for name, g0 in (("unbounded air", False), ("absorbing ground", True)):
        add("sky", name, "sky", 24, ground=g0, n_hist=1000000)
    for name, lay in (("lead then concrete", [("lead", pb), ("concrete", co)]),
                      ("concrete then lead", [("concrete", co), ("lead", pb)])):
        add("layers", name + ", beam", "plane", 8, layers=lay, E0=E511, n_hist=400000, kappa=0.45)
        add("layers", name + ", point", "through", 8, layers=lay, E0=E511, n_hist=400000, kappa=0.45,
            z_front=30.0, z_det=100.0)
    for name, lay in (("lead alone", [("lead", pb)]), ("concrete alone", [("concrete", co)])):
        add("layers", name + ", beam", "plane", 8, layers=lay, E0=E511, n_hist=400000, kappa=0.4)
        add("layers", name + ", point", "through", 8, layers=lay, E0=E511, n_hist=400000, kappa=0.4,
            z_front=30.0, z_det=100.0)
    add("duct", "end wall", "albedo", 8, cos0=1.0, lo=0.03, hi=0.045, n_hist=2000000)
    add("duct", "facing wall", "albedo", 8, cos0=g[2] / 2 / g[0], lo=0.95, hi=1.0, n_hist=1000000)
    add("duct", "floor", "direction", 8, cos0=g[2] / 2 / g[0], cos_out=g[2] / 2 / g[1], n_hist=400000)
    add("duct", "transport", "duct", 16, geom=g, n_hist=1500000)
    for name, kw in (("air response", {}), ("water response", {"water": True}),
                     ("water response, 0.5 % H", {"water": True, "h": 0.005})):
        add("tissue", name, "point", 8, n_hist=200000, **kw)
    for e in (0.5, 1.0):
        add("nbs", f"NIST concrete, {e:g} MeV", "point", 8, n_hist=200000, E0=e)
        add("nbs", f"NBS concrete, {e:g} MeV", "point", 8, n_hist=200000, E0=e, nbs=True)
        add("nbs", f"NIST concrete, hydrogen of NBS, {e:g} MeV", "point", 8, n_hist=200000, E0=e, h=0.0056)
    add("nee", "point detector", "nee", 16, n_hist=200000)
    for med in ("water", "concrete", "iron", "lead"):
        add("deep", med, "deep", 24, med=med, n_hist=600000)
    v = C.reg("vr_slab")
    k0 = L.decay_constant(v["scattering_ratio"])
    for k in (0.3, 0.6, k0, 0.9):
        add("window", f"{k:.4f}", "window", 16, T=v["thickness_mfp"], c=v["scattering_ratio"], n_hist=v["n_hist"], kappa=k)
    return out


def run(job):
    group, case, kind, k = job
    seed = k["seed"]
    if kind == "plane":
        r = L.plane_wall([(m.make_medium(a), t) for a, t in k["layers"]], k["E0"], n_hist=k["n_hist"],
                         kappa=k["kappa"], seed=seed, cos0=k.get("cos0", 1.0))
        v = {q: r[q] for q in ("X", "uncollided", "number", "fluence", "response", "B", "B_energy", "flights")}
        v.update({f"coll{i}": x for i, x in enumerate(r["by_collisions"])})
        v.update({f"spec{i}": x for i, x in enumerate(r["spec"])})
    elif kind == "through":
        r = L.point_through([(m.make_medium(a), t) for a, t in k["layers"]], k["E0"], k["z_front"], k["z_det"],
                            n_hist=k["n_hist"], kappa=k["kappa"], seed=seed)
        v = {q: r[q] for q in ("X", "B")}
    elif kind == "albedo":
        r = D.wall_reflection(m.make_medium("concrete"), E511, k["cos0"], k["lo"], k["hi"], n_hist=k["n_hist"],
                              seed=seed)
        v = {"alpha": r["alpha"], "total": r["total"]}
    elif kind == "direction":
        r = D.albedo_direction(m.make_medium("concrete"), E511, k["cos0"], k["cos_out"], math.pi / 2,
                               n_hist=k["n_hist"], seed=seed)
        v = {"alpha": r["alpha"], "one": r["one"]}
    elif kind == "sky":
        s = C.reg("skyshine")
        r = A.skyshine_nee(m.make_medium("air"), s["energy_MeV"], s["distances_m"], n_hist=k["n_hist"],
                           r_kill_mfp=6.0, ground=k["ground"], seed=seed)
        v = {f"R{d:.0f}": x for d, x in zip(r["d_m"], r["resp"])}
    elif kind == "duct":
        r = D.bent_duct_mc(m.make_medium("concrete"), E511, *k["geom"], n_hist=k["n_hist"], seed=seed)
        v = {"ratio": r["ratio"], "first": r["first"], **r["by_place"],
             **{"first_" + q: x for q, x in r["first_by_place"].items()}}
    elif kind == "point":
        med = nbs_concrete() if k.get("nbs") else concrete(k.get("h"))
        r = m.point_buildup(med, k.get("E0", 1.0), np.arange(0, 10.6, 0.5), n_hist=k["n_hist"], seed=seed,
                            response=water_response if k.get("water") else "air_kerma")
        v = {f"B{x}": float(m.interp_B(r, x)) for x in (1, 2, 4, 7, 10)}
    elif kind == "nee":
        r = m.point_buildup_nee(m.make_medium("concrete"), 1.0, [1.0, 3.0, 5.0], n_hist=k["n_hist"], seed=seed)
        v = {f"B{x}": float(b) for x, b in zip((1, 3, 5), r["B"])}
    elif kind == "deep":
        r = m.point_buildup(m.make_medium(k["med"]), 1.0, [9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5],
                            n_hist=k["n_hist"], seed=seed, split_mfp=1.0, split_factor=2)
        v = {f"B{x}": float(m.interp_B(r, x)) for x in (10, 12, 15)}
    else:
        r = L.slab_window(k["T"], k["c"], k["n_hist"], k["kappa"], seed=seed)
        v = {q: r[q] for q in ("T", "hits", "flights")}
    return group, case, {q: float(x) for q, x in v.items()}


def refresh(only=None):
    old = json.load(open(JSON, encoding="utf-8")) if os.path.exists(JSON) else {}
    todo = [j for j in jobs() if only is None or j[0] in only]
    todo.sort(key=lambda j: j[0] not in ("puzzle", "duct"))
    acc = {}
    with mp.Pool(12) as pool:
        for i, (g, c, v) in enumerate(pool.imap(run, todo)):
            acc.setdefault(g, {}).setdefault(c, []).append(v)
            print(i + 1, "of", len(todo), g, c, flush=True)
    for g, cases in acc.items():
        old[g] = {}
        for c, vs in cases.items():
            n = len(vs)
            old[g][c] = {"runs": n}
            for q in vs[0]:
                x = np.array([v[q] for v in vs])
                old[g][c][q] = float(x.mean())
                old[g][c]["se_" + q] = float(x.std(ddof=1) / math.sqrt(n))
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(old, fh, indent=1)


def load():
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    only = [a.split("=")[1].split(",") for a in sys.argv if a.startswith("--only=")]
    if "--refresh" in sys.argv or only or not os.path.exists(JSON):
        refresh(only[0] if only else None)
    d = load()
    r = C.Report()
    r.line("Monte Carlo runs on real walls (cache wall_runs.json)")
    for g, cases in d.items():
        rows = []
        for c, v in cases.items():
            for q in v:
                if q == "runs" or q.startswith(("se_", "spec")) or (q.startswith("coll") and g != "puzzle"):
                    continue
                rows.append([c, q, v[q], 100 * v["se_" + q] / v[q] if v[q] else 0.0])
        r.line("")
        r.line(g)
        r.table(["case", "quantity", "mean", "rel se %"], rows, ["s", "s", ".4e", ".2f"])
    r.save("companion/ch33/expected/wall_runs.txt")


if __name__ == "__main__":
    main()
