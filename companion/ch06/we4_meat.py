"""WE 6-4 (A): macroscopic cross sections of the HRR dispersion-fuel meat
(UAlx-Al, IAEA benchmark geometry), the aluminium cladding and the 38 C
coolant water; a volume-homogenized plate cell; the dilution cross
section per U-238 atom used in WE 6-10."""
from __future__ import annotations

import re

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def geometry():
    t, w, h = (float(x) / 10.0 for x in inp.reg("hrr.meat").split("x"))   # cm
    plates = int(inp.reg("hrr.plates_standard"))
    v_meat = t * w * h * plates
    u235 = float(inp.reg("hrr.u235_per_standard"))
    enr = float(inp.reg("hrr.enrichment")) / 100.0
    comp = inp.reg("hrr.meat_composition")
    wu = float(re.search(r"(\d+) wt% U", comp).group(1)) / 100
    rho_u = u235 / enr / v_meat
    rho_meat = rho_u / wu
    return dict(t=t, v_meat=v_meat, enr=enr, wu=wu, rho_u=rho_u,
                rho_meat=rho_meat, rho_al=rho_meat - rho_u)


def meat_densities(g):
    n235 = m.number_density(g["rho_u"] * g["enr"], inp.isotope_mass("U-235"))
    n238 = m.number_density(g["rho_u"] * (1 - g["enr"]),
                            inp.isotope_mass("U-238"))
    nal = m.number_density(g["rho_al"], inp.atomic_weight("Al"))
    return {"U-235": n235, "U-238": n238, "Al-27": nal}


def sig(dens):
    """Sigma_a, Sigma_f, nu Sigma_f, Sigma_s (free) in 1/cm (2200 m/s)."""
    nu = float(inp.u235()["nu_bar_thermal"]["value"])
    sa = sf = ss = 0.0
    for nuc, n in dens.items():
        a = (inp.xs(nuc, "sigma_f") + inp.xs(nuc, "sigma_g")
             if nuc.startswith("U") else inp.xs(nuc, "sigma_a"))
        sa += m.macro(n, a)
        if nuc == "U-235":
            sf += m.macro(n, inp.xs(nuc, "sigma_f"))
        ss += m.macro(n, inp.xs(nuc, "sigma_s_free"))
    return dict(sa=sa, sf=sf, nsf=nu * sf, ss=ss, st=sa + ss)


def solve():
    g = geometry()
    meat = meat_densities(g)
    s_meat = sig(meat)
    al = {"Al-27": m.number_density(inp.density("Al"),
                                    inp.atomic_weight("Al"))}
    s_al = sig(al)
    rho_w = inp.reg("materials06.water_density_38C")
    m_w = 2 * inp.atomic_weight("H") + inp.atomic_weight("O")
    n_w = m.number_density(rho_w, m_w)
    s_w = sig({"H-1": 2 * n_w, "O-16": n_w})
    # plate cell: meat, two clads, one water channel (per unit width)
    t_c = float(inp.reg("hrr.clad_thickness")) / 10.0
    t_w = float(inp.reg("hrr.water_channel")) / 10.0
    vol = {"meat": g["t"], "clad": 2 * t_c, "water": t_w}
    tot = sum(vol.values())
    frac = {k: v / tot for k, v in vol.items()}
    hom = {q: frac["meat"] * s_meat[q] + frac["clad"] * s_al[q]
           + frac["water"] * s_w[q] for q in ("sa", "sf", "nsf", "ss")}
    f_util = frac["meat"] * s_meat["sa"] / hom["sa"]
    # dilution cross section per U-238 atom (b): free-atom scattering of
    # every other atom, in the meat alone and in the homogenized cell
    ss8 = inp.xs("U-238", "sigma_s_free")
    sb_meat = (s_meat["ss"] - m.macro(meat["U-238"], ss8)
               ) / meat["U-238"] / m.BARN
    n238_cell = frac["meat"] * meat["U-238"]
    sb_cell = (frac["meat"] * (s_meat["ss"] - m.macro(meat["U-238"], ss8))
               + frac["clad"] * s_al["ss"]
               + frac["water"] * s_w["ss"]) / n238_cell / m.BARN
    return dict(g=g, meat=meat, s_meat=s_meat, s_al=s_al, s_w=s_w,
                frac=frac, hom=hom, f_util=f_util, sb_meat=sb_meat,
                sb_cell=sb_cell, n_w=n_w)
# [end: solve]


def main():
    x = solve()
    g = x["g"]
    r = Report()
    r.kv("meat volume per standard element", g["v_meat"], ".2f", "cm3")
    r.kv("uranium density in the meat", g["rho_u"], ".4f", "g/cm3")
    r.kv("meat density (72 wt% U)", g["rho_meat"], ".4f", "g/cm3")
    r.kv("aluminium density in the meat", g["rho_al"], ".4f", "g/cm3")
    for k, v in x["meat"].items():
        r.kv(f"N {k} in the meat", v, ".4e", "1/cm3")
    r.line()
    rows = []
    for name, s in [("meat", x["s_meat"]), ("Al clad", x["s_al"]),
                    ("H2O 38 C", x["s_w"]), ("cell (vol.)", x["hom"])]:
        rows.append([name, s["sa"], s["sf"], s["nsf"], s["ss"],
                     1 / (s["sa"] + s["ss"])])
    r.table(["region", "Sig_a", "Sig_f", "nuSig_f", "Sig_s", "lam_t cm"], rows,
            ["s", ".4g", ".4g", ".4g", ".4g", ".4g"])
    r.line("1/cm, 2200 m/s values (absorption: U sigma_f + sigma_g, ENDF8)")
    r.line()
    for k, v in x["frac"].items():
        r.kv(f"cell volume fraction {k}", v, ".4f")
    r.kv("thermal utilization (no flux dip)", x["f_util"], ".4f")
    r.kv("water / meat volume ratio", x["frac"]["water"] / x["frac"]["meat"], ".3f")
    r.kv("meat nu Sig_f / Sig_a", x["s_meat"]["nsf"] / x["s_meat"]["sa"], ".4f")
    r.kv("dilution sigma_d per U-238, meat", x["sb_meat"], ".1f", "b")
    r.kv("dilution sigma_d per U-238, cell", x["sb_cell"], ".1f", "b")
    r.save("companion/ch06/expected/we4_meat.txt")


if __name__ == "__main__":
    main()
