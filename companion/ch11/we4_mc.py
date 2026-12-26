"""WE 11-4 (M): why small worths are hard to resolve by Monte Carlo
k-differences; the statistics of delta-k.

Toy analog k-eigenvalue Monte Carlo in a one-speed slab (A-209), with and
without a thin central absorber of three strengths. Independent replicate
runs show (i) the true scatter of k against the sigma the code prints,
(ii) how often a single pair of runs resolves the worth, and (iii) the
histories needed for a 3-sigma result. A one-group diffusion estimate of
each worth is printed for comparison. Then the published ANL Monte Carlo
statistics are applied to the HRR target worths of WE 11-3.
"""
from __future__ import annotations

import math

import numpy as np

from common import R, model
from homayoun.report import Report, write_csv
from we3_targets import solve as targets_solve


def slabs():
    p = R("ch11.mc_slab")
    a, lw = p["a_cm"], p["layer_cm"]
    base = model.MCSlab(a, p["sigma_t"], p["sigma_s"], p["nu_sigma_f"])
    pert = [model.MCSlab(a, p["sigma_t"], p["sigma_s"], p["nu_sigma_f"],
                         a / 2 - lw / 2, a / 2 + lw / 2, d) for d in R("ch11.mc_dsa")]
    return base, pert


def diffusion_worth(sl: model.MCSlab, dsa: float) -> tuple[float, float]:
    """One-group diffusion (D = 1/3 Sigma_t, Marshak faces): exact and first
    order worth of the same layer."""
    m = model.one_group("mc", 1 / (3 * sl.st), sl.st - sl.ss, sl.nsf)
    h = 0.1
    mesh = model.slab_mesh([(sl.a, int(round(sl.a / h)), m)], bc=("marshak", "marshak"))
    s = model.solve(mesh)
    sel = model.layer_cells(mesh, sl.a / 2, R("ch11.mc_slab")["layer_cm"])
    mats = list(mesh.mats) + [model.add_absorption(m, (dsa,), "abs")]
    im = mesh.imat.copy()
    im[0, sel] = 1
    p = model.perturb(s, mesh.with_mats(imat=im, mats=mats))
    return s["k"], p["exact"], p["first"]


# [start: solve]
def solve():
    run = R("ch11.mc_run")
    keys = ("n", "inactive", "active", "replicates", "seed")
    n, ina, act, rep, seed = (run[k] for k in keys)
    base, pert = slabs()
    ref = [model.batch_stats(model.mc_keff(base, n, ina, act, seed + i)[0])
           for i in range(rep)]
    k_ref = np.array([k for k, _ in ref])
    sig_code = float(np.mean([s for _, s in ref]))
    sig_true = float(k_ref.std(ddof=1))
    rows = []
    for j, sl in enumerate(pert):
        s0 = seed + 1000 * (j + 1)
        out = [model.batch_stats(model.mc_keff(sl, n, ina, act, s0 + i)[0])
               for i in range(rep)]
        d = [model.drho_from_k(k_ref[i], ref[i][1], out[i][0], out[i][1])
             for i in range(rep)]
        resolved = sum(abs(v) > 2 * e for v, e in d) / rep
        mean = float(np.mean([v for v, _ in d]))
        sem = float(np.std([v for v, _ in d], ddof=1) / math.sqrt(rep))
        k_d, ex, fo = diffusion_worth(sl, sl.dsa)
        need = model.histories_needed(sig_true, n * act, ex, 3.0)
        sig1 = float(np.mean([e for _, e in d]))
        rows.append((sl.dsa, -ex, -mean, sem, sig1, resolved, need))
    sig_ref = np.array([e for _, e in ref])
    return (n * act, rep, k_ref, sig_code, sig_true, sig_ref), rows
# [end: solve]


def hrr_targets():
    """Histories per run for a 3-sigma k-difference of the WE 11-3 worths
    with the ANL statistics (sigma_k at 1e5 histories, TECDOC-643)."""
    sig = R("hrr_safety11.mc_fresh_sigma")[0]
    n0 = R("hrr_safety11.mc_histories")
    _, _, rows, _ = targets_solve()
    return sig, n0, [(t[0], t[6], model.histories_needed(sig, n0, t[5], 3.0)) for t in rows]


def main():
    (nh, rep, k_ref, sig_code, sig_true, sig_ref), rows = solve()
    r = Report()
    r.kv("histories per run", nh, "d")
    r.kv("independent replicates", rep, "d")
    r.kv("mean k of the reference runs", k_ref.mean(), ".5f")
    r.kv("sigma printed by one run (mean)", sig_code * 1e5, ".1f", "pcm")
    r.kv("sigma from the replicate scatter", sig_true * 1e5, ".1f", "pcm")
    r.kv("ratio (true / printed)", sig_true / sig_code, ".2f")
    r.line()
    r.line("Worth of the central layer, pcm (MC: mean of the replicate pairs):")
    r.table(["dSa", "diffusion", "MC mean", "MC s.e.", "sigma 1 pair",
             "resolved", "N for 3 sigma"],
            [[d, ex * 1e5, m * 1e5, se * 1e5, e * 1e5, f, nn] for d, ex, m, se, e, f, nn in rows],
            [".4f", ".1f", ".1f", ".1f", ".1f", ".2f", ".2e"])
    r.line()
    k = R("hrr_safety11.mc_fresh_keff")
    sk = R("hrr_safety11.mc_fresh_sigma")
    d, sd = model.drho_from_k(k[0], sk[0], k[1], sk[1])
    r.kv("ANL check: drho of four rods", f"{100 * d:.2f} +- {100 * sd:.2f} %")
    r.line()
    sig, n0, hrr = hrr_targets()
    r.line(f"HRR targets with the ANL statistics ({sig:.5f} at {n0:.0e} histories):")
    r.table(["target", "worth pcm", "N per run for 3 sigma"],
            [[a, b, c] for a, b, c in hrr], ["s", ".2f", ".2e"])
    r.save("companion/ch11/expected/we4_mc.txt")
    write_csv("diagrams/data/ch11-mc.csv", ["i", "k", "s"],
              [[i + 1, k, e] for i, (k, e) in enumerate(zip(k_ref, sig_ref))])
    write_csv("diagrams/data/ch11-mc-band.csv", ["i", "lo", "mid", "hi"],
              [[i, k_ref.mean() - sig_true, k_ref.mean(), k_ref.mean() + sig_true]
               for i in (0.5, rep + 0.5)])


if __name__ == "__main__":
    main()
