"""Plot data of Chapter 33's figures (diagrams/data/ch33-*.csv): numbers only."""
import math

import numpy as np

import common as C
from common import m
from homayoun.report import write_csv
import l_buildup as lb
import l_glass as lg
import l_gpdegeneracy as gd
import l_neutron as ln
import l_puzzle as lp
import l_sky as ls
import l_slab as lsl
import l_uncert as lu
import l_vr as lv
import model_voids as V

D = "diagrams/data/"
MEDIA = ("water", "concrete", "iron", "lead")


def main():
    med = {k: m.make_medium(k) for k in MEDIA}
    t = np.arange(0.0, 60.01, 1.0)
    write_csv(D + "ch33-narrow.csv", ["t"] + list(MEDIA),
              [[x] + [math.exp(-float(med[k].mu(1.0)) * x) for k in MEDIA] for x in t])
    E = np.geomspace(0.1, 10.0, 81)
    write_csv(D + "ch33-materials.csv", ["E"] + list(MEDIA),
              [[e] + [float(med[k].mu_rho(e)) for k in MEDIA] for e in E if e > 0.1001])
    v = lp.solve()
    write_csv(D + "ch33-puzzle.csv", ["n", "photons"], [[0, 1e7 * v["unc"]]] +
              [[i + 1, 1e7 * c] for i, c in enumerate(v["coll"])])
    x = np.arange(0.5, 10.01, 0.5)
    cols = [C.b_at(C.load_case(me, 1.0), x) for me in MEDIA]
    write_csv(D + "ch33-buildup-curves.csv", ["x", "water", "concrete", "iron", "lead"],
              [[x[i]] + [c[i] for c in cols] for i in range(x.size)])
    pub = m.xs_data()["nureg5740"]["exposure_buildup"]
    write_csv(D + "ch33-published.csv", ["x"] + list(MEDIA),
              [[z] + [pub[k][1.0][i] for k in MEDIA] for i, z in enumerate(pub["mfp"]) if z <= 10])
    case = C.load_case("concrete", 1.0)
    p, _ = m.gp_fit(lb.X_FIT, C.b_at(case, lb.X_FIT))
    C0, D0, _ = m.BERGER_CONCRETE_KERMA[1.0]
    xs = np.arange(0.25, 10.01, 0.25)
    write_csv(D + "ch33-fit-curves.csv", ["x", "gp", "berger"],
              [[z, float(m.gp_buildup(z, *p)), float(m.berger(z, C0, D0))] for z in xs])
    pts = [i for i, z in enumerate(case["mfp"]) if z <= 10.0 and i % 2 == 0]
    write_csv(D + "ch33-fit-points.csv", ["x", "B", "se"],
              [[case["mfp"][i], case["B"][i], case["se"][i]] for i in pts])
    rows = {q: gd.run_case(q, 1.0)[4] for q in ("concrete",)}["concrete"]
    fam = {k: par for k, par, _, _ in rows}
    write_csv(D + "ch33-gpdeg.csv", ["x", "free", "dm2", "d2"],
              [[z] + [float(m.gp_buildup(z, *fam[k])) for k in ("free", -2.0, 2.0)] for z in np.arange(1.0, 20.01, 0.5)])
    write_csv(D + "ch33-gpdeg-pub.csv", ["x", "B"], [[z, b] for z, b in zip(pub["mfp"], pub["concrete"][1.0])])
    L, rows = 200.0, []
    for a in np.geomspace(20.0, 1000.0, 30):
        ex = m.sievert_line(a, -L / 2, L / 2, 0.0)
        rows.append([a / 100.0, ex / (L / (4 * math.pi * a**2))])
    write_csv(D + "ch33-line.csv", ["a_m", "ratio"], rows)
    rho = m.nist_compound("concrete")["density_g_cm3"]
    write_csv(D + "ch33-removal.csv", ["H_wt_pct", "sigma"],
              [[h * 100, m.sigma_removal(ln.concrete_fractions(h), rho)] for h in np.linspace(0.002, 0.04, 20)])
    q = ln.slow_case(ln.concrete_fractions(ln.H_NIST), 2.30)
    xx = np.linspace(0.0, 120.0, 61)
    f, s = m.removal_diffusion_plane(xx, q["sig_r"], q["D"], q["sig_a"])
    write_csv(D + "ch33-hydro.csv", ["x", "fast", "slow"], [[xx[i], f[i], s[i]] for i in range(xx.size)])
    import json
    import os
    with open(os.path.join(C.ROOT, "companion", "ch33", "expected", "albedo.json"), encoding="utf-8") as fh:
        al = json.load(fh)
    write_csv(D + "ch33-albedo.csv", ["cos", "alpha"], [[c, a] for c, a in zip(al["cos_mid"], al["alpha_per_sr"])])
    d, single, first, full = ls.run()
    write_csv(D + "ch33-sky.csv", ["d_m", "single", "first", "full", "full_se"],
              [[d[i], single[i], first["resp"][i], full["resp"][i], full["se"][i]] for i in range(len(d))])
    write_csv(D + "ch33-glass.csv", ["E", "pbeq_mm"], [[r[0], r[3]] for r in lg.equivalence()])
    write_csv(D + "ch33-slab.csv", ["x"] + [f"{q}_{w}" for q in ("concrete", "lead") for w in ("wall", "point")],
              [[r[0], r[1], r[3], s_[1], s_[3]] for r, s_ in zip(lsl.compare("concrete"), lsl.compare("lead"))])
    write_csv(D + "ch33-dose.csv", ["E", "k"],
              [[e, float(m.air_kerma_response(e))] for e in np.geomspace(0.05, 3.0, 50)])
    mu = float(med["concrete"].mu(1.0))
    write_csv(D + "ch33-voids.csv", ["t", "solid", "f4", "f3", "f2"],
              [[z, math.exp(-mu * z)] + [V.mean_t_channel(mu, z, f) for f in (1e-4, 1e-3, 1e-2)]
               for z in np.arange(0.0, 100.1, 2.0)])
    ref, res = lv.slab_compare()
    write_csv(D + "ch33-vr.csv", ["k", "T", "se"],
              [[0, ref, 0.0]] + [[i + 1, r["T"], r["se"]] for i, r in enumerate(res)])
    write_csv(D + "ch33-uncert.csv", ["x", "lo", "hi"], [list(r) for r in lu.band()])
    print("figdata: csv files written")


if __name__ == "__main__":
    main()
