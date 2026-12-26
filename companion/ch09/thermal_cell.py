"""Chapter 9 lesson d / WE 9-2 data: thermal flux in the HRR LEU plate cell
by three methods -- flat flux, one-group diffusion (analytic two-region and
finite-difference four-region) and slab collision probabilities -- and the
thermal utilization f and disadvantage factor zeta each gives."""
from __future__ import annotations

import numpy as np

from common import meat_anl, model, reg, thermal_cp, thermal_regions
from homayoun.report import Report, write_csv


def two_region(tr):
    """Meat versus the volume-weighted rest of the half cell."""
    w = tr["widths"]
    t = sum(w[1:])
    sa_m = sum(tr["sa"][i] * w[i] for i in (1, 2, 3)) / t
    st_m = sum(tr["st"][i] * w[i] for i in (1, 2, 3)) / t
    return model.disadvantage_slab(w[0], tr["sa"][0], 1 / (3 * tr["st"][0]),
                                   t, sa_m, 1 / (3 * st_m))


# [start: solve]
def solve():
    meat = meat_anl("leu")
    tr = thermal_regions(meat)
    w, sa = tr["widths"], tr["sa"]
    fuel_u = tr["sa_u"] * w[0]
    others = [(sa[0] - tr["sa_u"]) * w[0]] + [sa[i] * w[i] for i in (1, 2, 3)]
    f_flat = model.f_flat(fuel_u, others)
    an = two_region(tr)
    # 1/f of the two-region model counts all meat absorption as "fuel";
    # move the Al of the meat to the non-fuel side
    zeta_an = an["zeta"]
    mod = sum(sa[i] * w[i] for i in (1, 2, 3))
    f_an = fuel_u / (sa[0] * w[0] + zeta_an * mod)
    d = [1 / (3 * s) for s in tr["st"]]
    x_fd, phi_fd, rg, h = model.slab_diffusion_fd(w, d, sa, tr["q"],
                                                  [40, 40, 120, 40])
    avg_fd = [float(np.sum(phi_fd[rg == r] * h[rg == r]) / w[r])
              for r in range(4)]
    f_fd = fuel_u * avg_fd[0] / sum(sa[r] * w[r] * avg_fd[r] for r in range(4))
    cp = thermal_cp(meat)
    out = {"flat": (f_flat, 1.0), "diffusion, 2 regions": (f_an, zeta_an),
           "diffusion, FD 4 regions": (f_fd, avg_fd[2] / avg_fd[0]),
           "collision probability": (cp["f"], cp["avg"][2] / cp["avg"][0])}
    return tr, an, out, (x_fd, phi_fd, avg_fd), cp
# [end: solve]


def main():
    tr, an, out, fd, cp = solve()
    r = Report()
    r.line("Thermal one-group constants of the half cell (1/cm), A-160")
    r.table(["region", "width cm", "Sigma_a", "Sigma_tr", "source"],
            [[n, tr["widths"][i], tr["sa"][i], tr["st"][i], tr["q"][i]]
             for i, n in enumerate(["meat", "clad", "water", "extra"])],
            ["s", ".4f", ".5f", ".4f", ".4f"])
    r.kv("meat: optical thickness (tr)", tr["st"][0] * 2 * tr["widths"][0], ".4f")
    r.kv("water: diffusion length", (1 / (3 * tr["st"][2] * tr["sa"][2])) ** 0.5,
         ".3f", "cm")
    r.line()
    r.kv("two-region diffusion: F", an["F"], ".5f")
    r.kv("two-region diffusion: E", an["E"], ".5f")
    r.line()
    r.table(["method", "f", "zeta = phi_w/phi_meat"],
            [[k, v[0], v[1]] for k, v in out.items()], ["s", ".4f", ".4f"])
    r.save("companion/ch09/expected/thermal_cell.txt")
    x_fd, phi_fd, avg_fd = fd
    vol = sum(tr["widths"])
    m_fd = float(np.sum(np.interp(cp["x"], x_fd, phi_fd) * cp["wsub"])) / vol
    m_cp = float(np.sum(cp["phi"] * cp["wsub"])) / vol
    write_csv("diagrams/data/ch09-flux.csv", ["x_mm", "cp", "fd"],
              [[x * 10, p / m_cp, np.interp(x, x_fd, phi_fd) / m_fd]
               for x, p in zip(cp["x"], cp["phi"])])


if __name__ == "__main__":
    main()
