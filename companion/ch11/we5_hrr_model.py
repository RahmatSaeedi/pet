"""WE 11-5 (N): the two-group HRR teaching model and its check against the
published benchmark results.

2D x-y finite-volume diffusion (A-200, A-201) with the EIR constants of
Ch 10 interpolated to the BOL burnup map; axial leakage D B_z^2. Prints
the mesh study, k against ANL, the 10 MW fluxes against ANL Table 11, the
trap-to-fuel ratio against three published calculations, and the generation
time from adjoint weighting against ANL (TECDOC-643). The thermal speed of
each material belongs to the spectrum of its constants (l_speeds.py, A-202).
"""
from __future__ import annotations

import numpy as np

from common import R, model, hrr_solution, lattice_centre, find, fuel_mask, axial
from homayoun.report import Report, write_csv

MESHES = [2, 4, 6, 8, 12, 24]
V_MAXWELL = 2.48e5        # cm/s, Maxwell spectrum at 293.6 K (l_speeds.py)


def normalise(sol):
    """Scale factor from the 2D shape to midplane flux (n/cm2/s) at the
    benchmark power, and the axial mean of the chopped cosine."""
    mesh = sol["mesh"]
    H, delta = axial()
    V = mesh.volumes()
    n = mesh.n
    fis = sum(np.array([mesh.mats[k].sf[g] for k in mesh.imat.ravel()])
              * sol["phi"][g * n:(g + 1) * n] * V for g in range(2)).sum()
    cbar = model.axial_mean(H, delta)
    rate = R("hrr.power") * 1e6 * R("hrr.fissions_per_joule")
    return rate / (fis * H * cbar), cbar


def material_of(mesh) -> np.ndarray:
    """'fuel', 'graphite' or 'water' for every cell of the mesh."""
    kind = ["fuel" if m.nsf[1] > 0 else "graphite" if m.name == "graphite" else "water"
            for m in mesh.mats]
    return np.array(kind)[mesh.imat.ravel()]


def generation_time(sol, weighted=True, v_thermal=None):
    """Lambda = <phi+, v^-1 phi> / <phi+, F phi> in s, and its parts: the fast
    group and the thermal group in fuel, water and graphite. weighted=False
    puts phi+ = 1 (no importance) for comparison; v_thermal puts one thermal
    speed into all materials."""
    mesh = sol["mesh"]
    n = mesh.n
    v = R("ch11.group_speed_cm_s")
    V = mesh.volumes()
    w = sol["phia"] if weighted else np.ones_like(sol["phia"])
    q = w * sol["phi"] / (w @ (sol["F"] @ sol["phi"]))
    parts = {"fast": (q[:n] * V).sum() / v["fast"]}
    where = material_of(mesh)
    for m in ("fuel", "water", "graphite"):
        parts[m] = (q[n:] * V)[where == m].sum() / (v_thermal or v[m])
    return sum(parts.values()), parts


def trap_ratios(sol):
    """Thermal flux of the trap centre and trap mean over the fuel mean."""
    mesh = sol["mesh"]
    f2 = model.group(sol["phi"], mesh, 1)
    V = mesh.volumes().reshape(mesh.ny, mesh.nx)
    fuel = fuel_mask(mesh).reshape(mesh.ny, mesh.nx)
    trap = (mesh.imat == mesh.tags["index"]["trap"])
    mean = (f2 * V)[fuel].sum() / V[fuel].sum()
    return (model.interp(f2, mesh, *lattice_centre(mesh, *find("T")[0])) / mean,
            (f2 * V)[trap].sum() / V[trap].sum() / mean)


# [start: solve]
def solve():
    conv = [(n, hrr_solution(n)["k"], *trap_ratios(hrr_solution(n)))
            for n in MESHES]
    # error ~ h^2: the two finest meshes (h halved) give the limit
    limit = [b + (b - a) / 3 for a, b in zip(conv[-2][1:], conv[-1][1:])]
    s = hrr_solution()
    mesh = s["mesh"]
    scale, cbar = normalise(s)
    f1 = model.group(s["phi"], mesh, 0) * scale
    f2 = model.group(s["phi"], mesh, 1) * scale
    V = mesh.volumes().reshape(mesh.ny, mesh.nx)
    fuel = fuel_mask(mesh).reshape(mesh.ny, mesh.nx)
    trap = (mesh.imat == mesh.tags["index"]["trap"])
    xt, yt = lattice_centre(mesh, *find("T")[0])
    mine = [(f1 * V)[fuel].sum() / V[fuel].sum() * cbar,
            (f2 * V)[fuel].sum() / V[fuel].sum() * cbar,
            (f2 * V)[trap].sum() / V[trap].sum() * cbar,
            model.interp(f2, mesh, xt, yt) * cbar,
            model.interp(f2, mesh, xt, yt)]
    anl = R("hrr_anl.flux_leu_bol")
    anl = [anl[2], anl[3], anl[4], anl[5], anl[6]]
    lam = (generation_time(s), generation_time(s, weighted=False),
           generation_time(s, v_thermal=V_MAXWELL))
    r_t, c_t = find("T")[0]
    pts = {"trap centre": (xt, yt),
           "next element": lattice_centre(mesh, r_t, c_t + 1),
           "graphite": lattice_centre(mesh, 0, c_t)}
    spec = []
    for nm, xy in pts.items():
        ph, pa = model.values_at(s, *xy)
        spec.append((nm, ph[1] / ph[0], pa[1] / pa[0]))
    return conv, limit, s, mine, anl, lam, (xt, yt), spec
# [end: solve]


def main():
    conv, limit, s, mine, anl, lam, (xt, yt), spec = solve()
    r = Report()
    mesh = s["mesh"]
    H, delta = axial()
    n = mesh.tags["n"]
    r.kv(f"cells x, y ({n} per pitch)", f"{mesh.nx} x {mesh.ny}")
    r.kv("unknowns (two groups)", 2 * mesh.n, "d")
    r.kv("axial buckling (pi/(H+2 delta))^2", mesh.bz2, ".4e", "1/cm2")
    r.kv("fission rate at 10 MW", R("hrr.power") * 1e6
         * R("hrr.fissions_per_joule"), ".3e", "1/s")
    r.kv("axial mean / midplane of c(z)", model.axial_mean(H, delta), ".4f")
    r.line()
    r.line("Mesh study; thermal flux of the trap centre and the trap mean over")
    r.line("the fuel mean. Limit: error ~ h^2, from the two finest meshes")
    r.table(["cells per pitch", "k", "centre/fuel", "mean/fuel"],
            [[str(c[0]), *c[1:]] for c in conv] + [["limit", *limit]],
            ["s", ".5f", ".3f", ".3f"])
    eir, cnea = (R(f"hrr_benchmark_labs.{q}_flux_leu_bol") for q in ("eir", "cnea"))
    r.kv("published centre/fuel: CNEA, ANL, EIR",
         f"{cnea[5] / cnea[3]:.2f}, {anl[3] / anl[1]:.2f}, {eir[7] / eir[2]:.2f}", "", "", 42)
    k_anl = R("hrr_anl.keff_leu_bol")
    r.kv("ANL DIF2D, LEU BOL, water trap", k_anl, ".5f")
    r.kv("EIR, five groups, LEU BOL", R("bench16.keff_leu_bol")[2], ".4f")
    r.kv(f"model ({n} per pitch) - ANL, rho", model.rho(s["k"]) - model.rho(k_anl), ".4f")
    r.kv(f"model ({n} per pitch) - EIR, rho", model.rho(s["k"])
         - model.rho(R("bench16.keff_leu_bol")[2]), ".4f")
    r.line()
    r.line("Fluxes at 10 MW, n/(cm2 s) (axial averages unless 'midplane'):")
    names = ["core fast (>0.625 eV)", "core thermal", "trap thermal",
             "trap centre thermal", "trap centre, midplane"]
    r.table(["quantity", "model", "ANL", "model/ANL"],
            [[nm, a, b, a / b] for nm, a, b in zip(names, mine, anl)],
            ["s", ".4e", ".4e", ".3f"])
    r.kv("trap/core thermal (model)", mine[2] / mine[1], ".2f")
    r.kv("trap/core thermal (ANL)", anl[2] / anl[1], ".2f")
    r.line()
    r.kv("Lambda, adjoint-weighted", lam[0][0] * 1e6, ".2f", "us")
    r.kv("Lambda, flux-weighted only", lam[1][0] * 1e6, ".2f", "us")
    r.kv("Lambda, ANL (TECDOC-643)", R("hrr.generation_time"), ".2f", "us")
    r.kv("Lambda, one speed 2.48e5 cm/s", lam[2][0] * 1e6, ".2f", "us")
    r.line("Parts of the generation time, us (thermal group by material):")
    r.table(["weight", "fast", "fuel", "water", "graphite"],
            [[nm, *(1e6 * p for p in lam[i][1].values())]
             for i, nm in ((0, "importance"), (1, "one"))],
            ["s", ".2f", ".2f", ".2f", ".2f"])
    r.line()
    r.table(["point", "phi2/phi1", "phi2+/phi1+"], [list(t) for t in spec],
            ["s", ".3f", ".3f"])
    r.save("companion/ch11/expected/we5_hrr_model.txt")
    j = mesh.cell(xt, yt) // mesh.nx
    x = mesh.xc()
    p = [model.group(s["phi"], mesh, g)[j] for g in (0, 1)]
    a = [model.group(s["phia"], mesh, g)[j] for g in (0, 1)]
    i0 = mesh.cell(xt, yt) % mesh.nx
    write_csv("diagrams/data/ch11-traverse.csv", ["x", "p1", "p2", "a1", "a2"],
              [[x[i], p[0][i] / p[0][i0], p[1][i] / p[0][i0], a[0][i] / a[0][i0],
                a[1][i] / a[0][i0]] for i in range(mesh.nx)])


if __name__ == "__main__":
    main()
