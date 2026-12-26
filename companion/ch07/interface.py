"""Lesson f-interface: a source in water next to the HRR graphite. The FD
solution keeps phi and J continuous at the interface while dphi/dx jumps
by the ratio of the diffusion coefficients; the analytic solution (water:
S/Sa + A cosh(x/L); graphite slab with a Marshak outer face) checks the
hand calculation. Writes diagrams/data/ch07-f-interface.csv."""
from __future__ import annotations

from common import ex, graphite_hrr, model, moderator
from homayoun.report import Report, write_csv
import lib_f

W_WATER, W_GRAPH = 10.0, 60.0


# [start: solve]
def solve():
    w = moderator("H2O")
    dg, sag, lg = graphite_hrr()
    s = ex("albedo_slab")["source_per_cm3_s"]
    water = {"D": w["D_cm"], "sa": w["sigma_a_cm"], "s": s}
    graph = {"D": dg, "sa": sag}
    n1, n2 = 400, 1200
    mesh = model.Mesh("slab", [(W_WATER, n1, water), (W_GRAPH, n2, graph)])
    phi = model.solve_fixed_source(mesh, "reflect", "marshak")
    i = n1 - 1                                       # last water cell
    j_face = model.face_current(mesh, phi, i)
    h = mesh.h
    g_w = (phi[i - 1] - phi[i]) / h[i]               # one-sided slopes
    g_g = (phi[i + 1] - phi[i + 2]) / h[i + 1]
    # analytic: graphite slab, zero flux 2D (Marshak) beyond its outer face
    a_ext = W_GRAPH + lib_f.marshak_zero(dg)
    gam = lib_f.reflector_ratio(dg, lg, a_ext)
    ell_w = (w["D_cm"] / w["sigma_a_cm"]) ** 0.5
    phi_i, j_i, _ = lib_f.interface_flux(s, w["sigma_a_cm"], w["D_cm"],
                                         ell_w, W_WATER, gam)
    return dict(phi=phi, mesh=mesh, i=i, J=j_face,
                Jw=w["D_cm"] * g_w, Jg=dg * g_g, gw=g_w, gg=g_g,
                Dw=w["D_cm"], Dg=dg, Lw=ell_w, Lg=lg, gam=gam,
                phi_a=phi_i, J_a=j_i, s=s, saw=w["sigma_a_cm"])
# [end: solve]


def main():
    s = solve()
    i, phi = s["i"], s["phi"]
    r = Report()
    r.line("Water (0-10 cm, uniform source) | graphite 1.7 (10-70 cm)")
    r.kv("phi, last water cell", phi[i], ".5e")
    r.kv("phi, first graphite cell", phi[i + 1], ".5e")
    r.kv("J through the interface face", s["J"], ".5e", "1/(cm2 s)")
    r.kv("J from water-side slope", s["Jw"], ".5e")
    r.kv("J from graphite-side slope", s["Jg"], ".5e")
    r.kv("slope ratio water/graphite", s["gw"] / s["gg"], ".3f")
    r.kv("D ratio graphite/water", s["Dg"] / s["Dw"], ".3f")
    r.line()
    r.line("Analytic (hand calculation)")
    r.kv("L water, L graphite", f"{s['Lw']:.3f}, {s['Lg']:.2f}", "", "cm")
    r.kv("J/phi of the graphite slab", s["gam"], ".5f")
    r.kv("interface flux", s["phi_a"], ".5e", "1/(cm2 s)")
    r.kv("interface current", s["J_a"], ".5e", "1/(cm2 s)")
    r.kv("interface flux / (S/Sa water)", s["phi_a"] * s["saw"] / s["s"],
         ".4f")
    r.save("companion/ch07/expected/interface.txt")
    m = s["mesh"]
    norm = s["saw"] / s["s"]
    rows = [[x, p * norm] for x, p in zip(m.x[::8], phi[::8])]
    write_csv("diagrams/data/ch07-f-interface.csv", ["x", "phi"], rows)


if __name__ == "__main__":
    main()
