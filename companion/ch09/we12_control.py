"""WE 9-12 (A): the control fuel element as a lattice. 17 fuel plates, 4
pure-Al plates and 2 water positions (absorber slots, blade withdrawn;
TECDOC-233 F-0). Element-averaged four factors: the 17 fuel cells as in
WE 9-1, the other 6 positions as plate-pitch cells of Al plate + water or of
water only, and the same U-238 effective resonance integral. Two values of f:
(a) the 6 positions see the thermal flux of the fuel-cell water;
(b) two zones in one-group diffusion, 17 homogenized fuel cells beside the 6
other positions, periodic: the flux in the wide water zone is higher. (b) is the
answer of the example; its water absorption is taken once from the lattice
spectrum and once from thick water (the spectrum of this zone lies between)."""
from __future__ import annotations

import numpy as np
from scipy.linalg import solveh_banded

from common import anl_water_thermal, cell_widths, extra_vf, four_factor, meat_anl, model, reg
from common import thermal_regions, xi_sigma_v
from homayoun.report import Report


# [start: solve]
def solve(al_density=None):
    meat = meat_anl("leu")
    d = four_factor("leu", meat)
    n_f, n_al, n_w = reg("hrr_lattice.cfe_layout")
    tr, cp, w = thermal_regions(meat), d["cp"], cell_widths()
    vw, va = extra_vf()
    t_pl = w[0] + w[1]                          # half plate thickness
    phi = cp["avg"][2]                          # fuel-cell water flux
    # thermal absorption per half cell (unit area)
    a_cell = sum(tr["sa"][r] * cp["avg"][r] * w[r] for r in range(4))
    a_u = tr["sa_u"] * cp["avg"][0] * w[0]
    r_al = ((al_density or reg("hrr_lattice.cfe_al_density"))
            / reg("hrr_lattice.clad_al_density"))
    sa_pl = tr["sa"][1] * r_al                  # Al plate at 1.7 g/cm3
    a_al = phi * (sa_pl * t_pl + tr["sa"][2] * w[2] + tr["sa"][3] * w[3])
    a_w = phi * (tr["sa"][2] * (t_pl + w[2]) + tr["sa"][3] * w[3])
    f_cfe = n_f * a_u / (n_f * a_cell + n_al * a_al + n_w * a_w)
    # slowing-down power of each kind of half cell
    empty = {"N5": 0.0, "N8": 0.0, "NAl": 0.0}
    xw = xi_sigma_v(empty, widths=[0, 0, 1, 0])      # water, per cm
    xc = xi_sigma_v(empty, widths=[0, 1, 0, 0])      # clad Al, per cm
    xx = xi_sigma_v(empty, widths=[0, 0, 0, 1])      # extra, per cm
    x_al = xc * r_al * t_pl + xw * w[2] + xx * w[3]
    x_w = xw * (t_pl + w[2]) + xx * w[3]
    x_tot = n_f * xi_sigma_v(meat) + n_al * x_al + n_w * x_w
    p_cfe = model.resonance_escape(n_f * meat["N8"] * w[0], d["I"], x_tot)
    k_cfe = model.k_four(d["eta"], f_cfe, p_cfe, d["eps"])
    m_cfe = reg("hrr.u235_per_standard") * n_f / reg("hrr.plates_standard")
    parts = {"a": (a_u, a_cell, a_al, a_w),
             "x": (xi_sigma_v(meat), x_al, x_w), "t_pl": t_pl}
    return d, f_cfe, p_cfe, k_cfe, m_cfe, parts
# [end: solve]


# [start: zones]
def zones(sa_water=None, n=4000):
    """Thermal flux of the two-zone element (half period: 17 + 6 half cells);
    returns the zone flux ratio, f of the element and the mesh estimate."""
    d, _, p_cfe, _, _, q = solve()
    meat = meat_anl("leu")
    tr, avg, w = thermal_regions(meat), d["cp"]["avg"], cell_widths()
    n_f, n_al, n_w = reg("hrr_lattice.cfe_layout")
    vw, va = extra_vf()
    b, n_s = sum(w), n_al + n_w
    # zone 1: flux-volume weighted fuel cell
    vol = sum(a * t for a, t in zip(avg, w))
    sa1 = sum(tr["sa"][r] * avg[r] * w[r] for r in range(4)) / vol
    st1 = sum(tr["st"][r] * avg[r] * w[r] for r in range(4)) / vol
    su1 = tr["sa_u"] * avg[0] * w[0] / vol
    # zone 2: water and aluminium of the six positions, mixed
    r_al = reg("hrr_lattice.cfe_al_density") / reg("hrr_lattice.clad_al_density")
    v_w = (n_al * w[2] + n_w * (q["t_pl"] + w[2]) + n_s * vw * w[3]) / (n_s * b)
    v_a = (n_al * q["t_pl"] * r_al + n_s * va * w[3]) / (n_s * b)
    sw = sa_water or tr["sa"][2]
    sa2 = v_w * sw + v_a * tr["sa"][1] * sw / tr["sa"][2]
    st2 = v_w * tr["st"][2] + v_a * tr["st"][1]
    s1, s2 = q["x"][0] / b, (n_al * q["x"][1] + n_w * q["x"][2]) / (n_s * b)

    def run(m):
        h = (n_f + n_s) * b / m
        fuel = (np.arange(m) + 0.5) * h < n_f * b
        sa, dif = np.where(fuel, sa1, sa2), 1 / (3 * np.where(fuel, st1, st2))
        c = 2 * dif[:-1] * dif[1:] / (dif[:-1] + dif[1:]) / h
        ab = np.zeros((2, m))
        ab[1] = sa * h
        ab[1, :-1] += c
        ab[1, 1:] += c
        ab[0, 1:] = -c
        phi = solveh_banded(ab, np.where(fuel, s1, s2) * h)
        return phi[~fuel].mean() / phi[fuel].mean(), su1 * phi[fuel].sum() / (sa * phi).sum()
    ratio, f = run(n)
    return {"ratio": ratio, "f": f, "p": p_cfe, "k": model.k_four(d["eta"], f, p_cfe, d["eps"]),
            "k_std": d["k"], "mesh": abs(run(2 * n)[1] - f) * 4 / 3, "width": 2 * n_s * b}
# [end: zones]


def main():
    d, f, p, k, m, q = solve()
    w, (vw, va) = cell_widths(), extra_vf()
    r = Report()
    r.kv("U-235 per control element (17/23)", m, ".1f", "g")
    r.line()
    r.line("Half cells of the control element (cm; water flux = fuel-cell")
    r.line("water flux; Al plate at the printed density)")
    r.table(["half cell", "count", "plate", "water", "extra"],
            [["fuel (meat+clad)", 17, w[0] + w[1], w[2], w[3]],
             ["Al plate", 4, q["t_pl"], w[2], w[3]],
             ["water only", 2, 0.0, q["t_pl"] + w[2], w[3]]],
            ["s", "d", ".4f", ".4f", ".4f"])
    r.kv("extra region: water / Al fraction", vw, ".4f")
    r.kv("  Al fraction", va, ".4f")
    a_u, a_c, a_al, a_w = q["a"]
    r.line()
    r.line("Thermal absorption per half cell (unit area, meat flux = 1)")
    r.table(["quantity", "value"],
            [["uranium, fuel cell", a_u], ["all, fuel cell", a_c],
             ["Al-plate cell", a_al], ["water-only cell", a_w]],
            ["s", ".6f"])
    x_f, x_al, x_w = q["x"]
    r.line()
    r.line("Slowing-down power xi Sigma_p per half cell (unit area)")
    r.table(["half cell", "xi Sigma_p t"],
            [["fuel cell", x_f], ["Al-plate cell", x_al],
             ["water-only cell", x_w]], ["s", ".6f"])
    r.line()
    r.table(["factor", "standard", "control"],
            [["eta", d["eta"], d["eta"]], ["f", d["f"], f], ["p", d["p"], p],
             ["epsilon", d["eps"], d["eps"]], ["k_inf", d["k"], k]],
            ["s", ".5f", ".5f"])
    r.kv("k_inf control / standard", k / d["k"], ".4f")
    r.kv("standard constants overestimate by", 100 * (d["k"] / k - 1),
         ".2f", "%")
    k27 = solve(reg("hrr_lattice.clad_al_density"))[3]
    r.kv("k_inf control, Al plates at 2.70", k27, ".5f")
    r.line()
    r.line("Two zones in diffusion: 17 fuel cells beside the 6 other positions")
    z = [zones(), zones(anl_water_thermal()[1])]
    r.table(["water absorption", "flux ratio", "f", "p", "k_inf", "std/control - 1, %"],
            [[n, x["ratio"], x["f"], x["p"], x["k"], 100 * (x["k_std"] / x["k"] - 1)]
             for n, x in zip(("lattice spectrum", "thick water"), z)],
            ["s", ".3f", ".4f", ".4f", ".4f", "+.1f"])
    r.kv("width of the six positions", z[0]["width"], ".2f", "cm")
    r.kv("mesh estimate of f", z[0]["mesh"], ".1e")
    r.save("companion/ch09/expected/we12_control.txt")


if __name__ == "__main__":
    main()
