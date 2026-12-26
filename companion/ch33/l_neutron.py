"""Lessons 9-11: neutron removal (WE 33-3), hydrogenous and borated shields,
capture gammas (WE 33-7).  Removal data: ORNL-RSIC-26 Table A-1 (Zoller)."""
import math

import numpy as np

import common as C
import slow_constants as SC
from common import m
from homayoun import data

NA = m.NA
PUB = m.xs_data()["removal33"]
#: B-10(n,alpha): share of the captures that leave Li-7 excited (tag b, Yue et al. 2018).
BR_B10_ALPHA1 = float(PUB["b10_branch"]["value"])
H_NIST = 0.0221              # hydrogen of the NIST 'ordinary concrete' (tag a)


def concrete_fractions(h_wt: float) -> dict:
    """NIST concrete with hydrogen replaced by h_wt (others rescaled to 1)."""
    c = m.nist_compound("concrete")["mass_fraction_by_Z"]
    frac = {m.Z_SYMBOL[z]: w for z, w in c.items() if z != 1}
    tot = sum(frac.values())
    out = {k: v * (1.0 - h_wt) / tot for k, v in frac.items()}
    out["H"] = h_wt
    return out


# [start: solve]
def removal_scan():
    s = C.reg("neutron_wall")
    rho = m.nist_compound("concrete")["density_g_cm3"]
    rows = []
    for h in s["h_mass_fraction_scan"]:
        sig = m.sigma_removal(concrete_fractions(h), rho)
        rows.append((h, sig, math.exp(-sig * s["concrete_cm"]), math.log(10) / sig))
    return rows
# [end: solve]


def anl_removal():
    """Microscopic fission-neutron removal cross sections of ANL-6000
    (Grotenhuis 1959, after Chapman and Storrs), tag (b), read BY NAME from
    Chapter 24's register entries; converted to cm2/g with the book's atomic
    weights.  A second compilation reached by a different route (per-element
    microscopic values) from the water-inferred hydrogen of this chapter."""
    w = data.reg("materials24.water_removal")
    o = data.reg("materials24.removal_other_elements")
    aw = data.nuclear()["atomic_weight"]
    barn = {"H": w["H_b"], "O": w["O_b"], "C": o["C_b"], "Al": o["Al_b"],
            "Fe": o["Fe_b"]}
    return {k: NA * 1.0e-24 * b / float(aw[k]["value"])
            for k, b in barn.items()}


def anl_comparison():
    """(rows, water, poly): per-element ANL/RSIC (+ inferred H), water
    Sigma_R both ways, polyethylene Sigma_R (rho 0.94) both ways."""
    anl = anl_removal()
    h_inf = m.removal_hydrogen()
    ours = {"H": h_inf, **{k: m.SIGMA_R_RHO[k] for k in ("O", "C", "Al", "Fe")}}
    rows = [(k, anl[k], ours[k], anl[k] / ours[k] - 1.0)
            for k in ("H", "O", "C", "Al", "Fe")]
    wd = {"H": 0.111898, "O": 0.888102}
    w_ours = sum(wd[k] * ours[k] for k in wd)
    w_anl = sum(wd[k] * anl[k] for k in wd)
    aw = data.nuclear()["atomic_weight"]
    mH, mC = 2 * float(aw["H"]["value"]), float(aw["C"]["value"])
    fpe = {"H": mH / (mH + mC), "C": mC / (mH + mC)}
    p_ours = 0.94 * sum(fpe[k] * ours[k] for k in fpe)
    p_anl = 0.94 * sum(fpe[k] * anl[k] for k in fpe)
    return rows, (w_ours, w_anl), (p_ours, p_anl)


def dry_and_error():
    """Sensitivity rows for WE 33-3 from the same scan convention:
    H = 0 through concrete_fractions(0.0), and +-10 % on (Sigma_R/rho)_H at
    the 2.2 wt % row.  Returns (sig0, T0, T0/T22, [(label, T, T/T22 - 1)])."""
    s = C.reg("neutron_wall")
    rho = m.nist_compound("concrete")["density_g_cm3"]
    t = s["concrete_cm"]
    h0 = m.removal_hydrogen()
    sig22 = m.sigma_removal(concrete_fractions(0.022), rho)
    t22 = math.exp(-sig22 * t)
    sig0 = m.sigma_removal(concrete_fractions(0.0), rho)
    out = []
    for lab, f in (("H x 1.10", 1.10), ("H x 0.90", 0.90)):
        sg = m.sigma_removal(concrete_fractions(0.022), rho, h0 * f)
        tt = math.exp(-sg * t)
        out.append((lab, tt, tt / t22 - 1.0))
    return sig0, math.exp(-sig0 * t), math.exp(-sig0 * t) / t22, out


def ordinary():
    """The Portland concrete of PNNL-15870 Rev. 1 (1.0 % hydrogen, tag b):
    (Sigma_R, transmission of the wall of WE 33-3, ratio to the wet concrete)."""
    p = PUB["portland_concrete"]
    sig = m.sigma_removal(p["mass_fraction"], p["density_g_cm3"])
    t = C.reg("neutron_wall")["concrete_cm"]
    wet = m.sigma_removal(concrete_fractions(H_NIST), m.nist_compound("concrete")["density_g_cm3"])
    return sig, math.exp(-sig * t), math.exp((wet - sig) * t)


def drying(h_to=0.005):
    """One and the same wall loses water until its hydrogen is h_to by weight:
    mass AND density go down.  (water lost g/cm3, new density, Sigma_R, flux
    behind the wall over the flux behind the wet wall)."""
    rho = m.nist_compound("concrete")["density_g_cm3"]
    sig = m.sigma_removal(concrete_fractions(H_NIST), rho)
    w = rho * (H_NIST - h_to) / (SC.WATER["H"] - h_to)
    sw = m.sigma_removal(SC.WATER, 1.0)
    new = sig - w * sw
    return w, rho - w, new, math.exp((sig - new) * C.reg("neutron_wall")["concrete_cm"])


def rsic_fit(rho, water_pct):
    """Sigma_R of a concrete from its density and water content, ORNL-RSIC-26
    Eq. 35 (a fit to published curves, stated good to about 10 %)."""
    a, b, c = PUB["rsic26_concretes"]["fit_eq35"]
    return a + b * rho + c * water_pct


def point_source(S=1.0e10, r=200.0, t=100.0):
    """Fast flux of a point source behind t cm of concrete, distance r (cm)."""
    open_ = S / (4 * math.pi * r * r)
    rows = [("H 2.2 %", m.sigma_removal(concrete_fractions(0.022), 2.30)), ("Portland, H 1.0 %", ordinary()[0])]
    return open_, [(n, s, math.exp(-s * t), open_ * math.exp(-s * t)) for n, s in rows]


def water_check():
    h = m.removal_hydrogen()
    return h, m.sigma_removal({"H": 0.111898, "O": 0.888102}, 1.0, h)


def plane_profile():
    """Slow flux behind the fast flux, constants from the composition."""
    s, x = slow_case(concrete_fractions(H_NIST), 2.30), np.array([10.0, 30.0, 60.0, 100.0])
    f, sl = m.removal_diffusion_plane(x, s["sig_r"], s["D"], s["sig_a"])
    return s, list(zip(x, f, sl, sl / f))


def slow_case(frac, rho):
    """Constants of a concrete, and the ratio slow/fast far from the face:
    Sigma_R / (Sigma_a2 - D Sigma_R^2) when kappa > Sigma_R."""
    s = dict(SC.constants(frac, rho), sig_r=m.sigma_removal(frac, rho))
    s["limit"] = s["sig_r"] / (s["sig_a"] - s["D"] * s["sig_r"] ** 2)
    s["front"] = s["sig_r"] / (s["D"] * (s["kappa"] ** 2 - s["sig_r"] ** 2))
    return s


def sn_of(nuc_plus: str, nuc: str):
    me = data.nuclear()["mass_excess"]
    return me[nuc]["value"] + me["n"]["value"] - me[nuc_plus]["value"]


def capture_table():
    """S_n (keV) of the compound nucleus from mass excesses (Ch 3 AME2020)."""
    pairs = [("H-2", "H-1"), ("N-15", "N-14"), ("O-17", "O-16"), ("Si-29", "Si-28"),
             ("Fe-57", "Fe-56"), ("Al-28", "Al-27")]
    return [(p, t, sn_of(p, t)) for p, t in pairs]


def boron():
    me = data.nuclear()["mass_excess"]
    q_tot = me["B-10"]["value"] + me["n"]["value"] - me["He-4"]["value"] - me["Li-7"]["value"]
    q_exc = q_tot - 477.612
    return q_tot, q_exc, BR_B10_ALPHA1


def poly_layer():
    s = C.reg("capture")
    rho, wB, t = 0.94, s["boron_wt_fraction"], s["borated_layer_cm"]
    nx = data.nuclear()["neutron_xs"]["nuclides"]
    sH, sB = [(v["value"] if isinstance(v, dict) else v) for v in (nx["H-1"]["sigma_a"], nx["B-10"]["sigma_a"])]
    wH = (1 - wB) * 2.016 / 14.027
    NH = rho * wH * NA / 1.00794
    ab, aw_b = C.reg("b10_abundance_teaching")["fraction"], C.reg("boron_atomic_weight_teaching")["amu"]
    NB10 = rho * wB * ab * NA / aw_b
    aH, aB = NH * sH * 1e-24, NB10 * sB * 1e-24
    return aH, aB, aB / (aH + aB), 1.0 / (aH + aB)


def main():
    r = C.Report()
    h, sw = water_check()
    r.line("Removal cross section per mass, element table (cm2/g) and inferred H")
    r.line(f"  H inferred from water 0.1030 /cm: {h:.4f} cm2/g (check water: {sw:.4f} /cm)")
    rows, (w_o, w_a), (p_o, p_a) = anl_comparison()
    r.line()
    r.line("Second compilation: ANL-6000 (Chapter 24, tag b), cm2/g from the")
    r.line("book's atomic weights, against ORNL-RSIC-26 / inferred hydrogen")
    r.table(["element", "ANL-6000", "this chapter", "ANL/this-1"],
            [list(x) for x in rows], ["s", ".5f", ".5f", "+.1%"])
    r.line(f"  water Sigma_R /cm: this chapter {w_o:.5f}, ANL-6000 {w_a:.5f}")
    r.line(f"  ANL/this-1 = {w_a / w_o - 1:+.1%}")
    r.line(f"  polyethylene /cm: this chapter {p_o:.5f}, ANL C and H {p_a:.5f}")
    r.line(f"  ANL/this-1 = {p_a / p_o - 1:+.1%}")
    r.line()
    r.line("WE 33-3: 100 cm concrete, NIST composition with H varied")
    r.table(["H wt", "Sigma_R /cm", "fast transmission", "TVL cm"],
            [list(x) for x in removal_scan()], [".4f", ".5f", ".3e", ".1f"])
    s_o, t_o, f_o = ordinary()
    r.line()
    r.line(f"Portland concrete of PNNL-15870 (H 1.0 %): Sigma_R {s_o:.4f} /cm,")
    r.line(f"  transmission of 100 cm {t_o:.2e}, {f_o:.1f} x the concrete with H 2.21 %")
    w, rho_d, s_d, f_d = drying()
    r.line("The same wall dries from H 2.21 % to 0.5 % (mass and density fall):")
    r.line(f"  water lost {w:.3f} g/cm3, density {rho_d:.2f}, Sigma_R {s_d:.4f} /cm,")
    r.line(f"  flux behind 100 cm {f_d:.0f} x")
    rs = PUB["rsic26_concretes"]
    r.line("Nine ordinary concretes of ORNL-RSIC-26 Table 4: "
           f"{min(rs['ordinary_per_cm']):.3f} to {max(rs['ordinary_per_cm']):.3f} /cm,")
    r.line(f"  water {min(rs['ordinary_water_pct'])} to {max(rs['ordinary_water_pct'])} %")
    wp = 100 * H_NIST / SC.WATER["H"]
    fit = rsic_fit(2.30, wp)
    here = m.sigma_removal(concrete_fractions(H_NIST), 2.30)
    r.line(f"Eq. 35 of the same report, density 2.3, water {wp:.1f} %: {fit:.4f} /cm,")
    r.line(f"  element sum {here:.4f} /cm ({here / fit - 1:+.1%})")
    h6 = rs["heated_o6"]
    dr = h6["density"][0] - h6["density"][-1]
    r.line(f"Concrete O-6 heated: density {h6['density'][0]} to {h6['density'][-1]}, measured Sigma_R "
           f"{h6['measured_per_cm'][0]:.3f} to {h6['measured_per_cm'][-1]:.3f}")
    r.line(f"  loss x 0.103 = {dr * 0.103:.4f} /cm, measured fall "
           f"{h6['measured_per_cm'][0] - h6['measured_per_cm'][-1]:.4f} /cm")
    r.line()
    op, pr = point_source()
    r.line(f"Point source 1e10 fast n/s, 2 m, 1 m of concrete: open {op:.3e} /cm2 s")
    r.table(["concrete", "Sigma_R", "exp", "flux"], [list(x) for x in pr], ["s", ".4f", ".2e", ".3g"])
    s, prof = plane_profile()
    r.line()
    aH, aB, _, _ = poly_layer()
    st = SC.WESTCOTT * (aH + aB)
    r.line(f"Borated layer, Sigma_a averaged over a thermal spectrum: {st:.2f} /cm,")
    r.line(f"  through 1 cm {math.exp(-st):.3f} (2200 m/s value: {math.exp(-aH - aB):.3f})")
    r.line("Slow-neutron constants from the composition (slow_constants.py)")
    r.line(f"  transport cross section of bound hydrogen {SC.sigma_tr_hydrogen():.1f} b")
    cases = [("concrete, H 2.21 %", s), ("Portland, H 1.0 %", slow_case(PUB["portland_concrete"]["mass_fraction"], 2.30))]
    r.table(["concrete", "Sigma_R", "D cm", "Sigma_a2", "of H", "kappa", "limit"],
            [[n, q["sig_r"], q["D"], q["sig_a"], q["sig_a_H"], q["kappa"], q["limit"]] for n, q in cases],
            ["s", ".4f", ".3f", ".5f", ".5f", ".3f", ".1f"])
    r.line("  limit of slow/fast when D is changed:")
    r.table(["D cm", "kappa", "limit"],
            [[D, math.sqrt(s["sig_a"] / D), s["sig_r"] / (s["sig_a"] - D * s["sig_r"] ** 2)]
             for D in (0.85 * s["D"], s["D"], 1.15 * s["D"], 0.55)], [".3f", ".3f", ".1f"])
    gr = data.nuclear()["diffusion_data"]["moderators_20C"]["graphite"]
    r.line(f"  graphite: 1/L {1 / gr['L_cm']:.4f} /cm, Sigma_R {gr['density'] * m.SIGMA_R_RHO['C']:.4f} /cm")
    r.line()
    r.line(f"Removal-diffusion, concrete H 2.21 wt: Sigma_R {s['sig_r']:.5f} /cm,")
    r.line(f"  factor in front {s['front']:.2f}")
    r.table(["x cm", "fast", "slow", "slow/fast"], [list(x) for x in prof],
            [".0f", ".3e", ".3e", ".3f"])
    r.line()
    r.line("Neutron separation energies S_n (keV) from AME2020 mass excesses")
    r.table(["compound", "target", "S_n keV"], [list(x) for x in capture_table()],
            ["s", "s", ".1f"])
    q, qe, br = boron()
    r.line()
    r.line(f"B-10(n,alpha): Q to Li-7 ground {q:.1f} keV, to 477.6 level {qe:.1f}")
    r.line(f"  branch to the 477.6-keV level {br:.4f} (Yue et al. 2018, tag b)")
    aH, aB, fB, L = poly_layer()
    r.line(f"Borated polyethylene: Sigma_a H {aH:.4f}, B-10 {aB:.4f} /cm")
    r.line(f"  boron share {fB:.3f}, mean absorption path {L:.3f} cm")
    r.save("companion/ch33/expected/l_neutron.txt")


if __name__ == "__main__":
    main()
