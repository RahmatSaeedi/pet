"""Chapter 19, group g: conductivity of a dispersion meat (bounds, Maxwell),
burnup effects (fission density, degraded conductivity), and the oxide layer.

Outputs: expected/l_dispersion.txt, l_burnup.txt, l_oxide.txt; plot data
diagrams/data/ch19-kmeat.csv.
"""
from __future__ import annotations

from c19 import R, Report, write_csv, model, plate, fission, ch06, k_oxide
from c19 import oxide_band, oxide_cases, fission_density_ch24
from lessons_cd import base


def dispersion():
    p = plate()
    ph = R("ch19.dispersion_phases")
    km = ph["k_matrix_W_per_mK"]
    k_leu = R("hrr.meat_conductivity") * 100
    k_heu = R("plate19.meat_conductivity_heu") * 100
    r = Report()
    r.kv("matrix Al (teaching value)", km, ".1f", "W/(m K)")
    r.kv("LEU meat (benchmark)", k_leu, ".1f", "W/(m K)")
    r.kv("HEU meat (benchmark)", k_heu, ".1f", "W/(m K)")
    r.kv("HEU / LEU", k_heu / k_leu, ".3f")
    from c19 import read_kv
    al = read_kv("companion/ch06/expected/we4_meat.txt", "aluminium density in the meat")
    r.kv("Al in the LEU meat (Ch 6)", al, ".4f", "g/cm3")
    r.kv("its volume share at 2.699 g/cm3", al / R("water13.al_density"), ".4f")
    r.line("bounds and Maxwell for insulating particles (k_d = 0) and k_d = 20")
    rows = []
    for phi in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        lo20, hi20 = model.wiener_bounds(km, 20.0, phi)
        rows.append([phi, hi20, model.maxwell(km, 20.0, phi), lo20, model.maxwell(km, 0.0, phi)])
    r.table(["phi", "parallel", "Maxwell 20", "series 20", "Maxwell 0"], rows,
            [".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line("dispersed fraction that reproduces the benchmark values (Maxwell)")
    rows = []
    for kd in ph["k_particle_W_per_mK"]:
        rows.append([kd, model.maxwell_phi(km, kd, k_heu), model.maxwell_phi(km, kd, k_leu)])
    r.table(["k_d W/mK", "phi HEU", "phi LEU"], rows, [".0f", ".3f", ".3f"])
    # the particle share that the uranium content needs, and Maxwell forwards
    ph24 = R("materials24.ualx_phases")
    rho3, w3, rho_al = ph24["rho_UAl3"], ph24["w_UAl3"], R("water13.al_density")
    rho_u = read_kv("companion/ch06/expected/we4_meat.txt", "uranium density in the meat")
    v_leu = rho_u / (w3 * rho3)
    bound = rho_u * (1 - w3) / w3
    wu = R("plate19.meat_uranium_mass_fraction_heu")
    vp, va = wu / w3 / rho3, (1 - wu / w3) / rho_al
    v_heu = vp / (vp + va)
    r.line("particle share if the compound is UAl3 (Ch 24 phase data)")
    r.kv("uranium density of the LEU meat", rho_u, ".2f", "g/cm3")
    r.kv("LEU: particle share", v_leu, ".3f")
    r.kv("LEU: Al bound in the particles", bound, ".3f", "g/cm3")
    r.kv("LEU: free Al share of the volume", (al - bound) / rho_al, ".3f")
    r.kv("HEU (21 wt% U): particle share, no voids", v_heu, ".3f")
    r.kv("Maxwell forwards, k_d 20, LEU", model.maxwell(km, 20.0, v_leu), ".1f", "W/(m K)")
    r.kv("Maxwell forwards, k_d 20, HEU", model.maxwell(km, 20.0, v_heu), ".1f", "W/(m K)")
    r.line("Maxwell at the particle share of the LEU meat, for other k_d")
    for kd in (0.0, 10.0, 20.0, 30.0):
        r.kv(f"  k_d {kd:.0f}", model.maxwell(km, kd, v_leu), ".1f", "W/(m K)")
    v24 = R("ch19.core_estimates")["u3si2_volume_share"]
    r.kv("Maxwell at share 0.39 (U3Si2, Ch 24), k_d 10",
         model.maxwell(km, 10.0, v24), ".0f", "W/(m K)")
    pore = R("ch19.core_estimates")["u3si2_pore_share"]
    for kd in (10.0, 20.0):      # particles in the matrix first, then the pores
        solid = model.maxwell(km, kd, v24 / (1 - pore))
        r.kv(f"  the same with {100 * pore:.1f} % pores, k_d {kd:.0f}",
             model.maxwell(solid, 0.0, pore), ".0f", "W/(m K)")
    r.save("companion/ch19/expected/l_dispersion.txt")
    # the curves of the figure (two bounds and Maxwell) are written by lessons_v5.data
    umo = R("materials19.umo_dispersion_k")
    write_csv("diagrams/data/ch19-kmeat.csv", ["F_1e21", "k"],
              [[F / 1e21, k] for F, k in zip(umo["fission_density_per_cm3"], umo["k_W_per_mK"])])


def burnup():
    p, q3, prod, h, Tb = base()
    comp, sf, sg = fission()
    N235 = ch06()["N235"]
    umo = R("materials19.umo_dispersion_k")
    r = Report()
    c24 = fission_density_ch24()
    own = model.fission_density(c24["B"], N235, sf, sg)
    f_spec = 1.0 / (1.0 + c24["alpha"])
    r.kv("this chapter: fission share sigma_f / sigma_a", sf / (sf + sg), ".4f")
    r.kv("this chapter: F_d at the discharge burnup", own, ".4e", "1/cm3")
    r.kv("Ch 24 (used): F_d at the discharge burnup", c24["F"], ".4e", "1/cm3")
    r.kv("  discharge burnup (Ch 24)", c24["B"] * 100, ".0f", "%")
    r.kv("Ch 24 / this chapter", c24["F"] / own, ".4f")
    r.kv("Ch 14 spectrum alpha of U-235", c24["alpha"], ".4f")
    r.kv("  U-235 fission share 1/(1+alpha)", f_spec, ".4f")
    r.kv("  factor vs sigma_f/sigma_a", f_spec / (sf / (sf + sg)), ".4f")
    r.kv("Ch 14 U-235 share of all fissions", c24["share235"], ".4f")
    r.kv("  factor 1/share", 1.0 / c24["share235"], ".4f")
    r.kv("product of the two factors", f_spec / (sf / (sf + sg)) / c24["share235"], ".4f")
    r.kv("rebuilt B N235 / (1+alpha) / share", c24["B"] * N235 * f_spec / c24["share235"], ".4e", "1/cm3")
    rows = []
    for bu in (0.05, 0.25, 0.45, 0.50):
        fo = model.fission_density(bu, N235, sf, sg)
        fd = c24["F"] * bu / c24["B"]
        rows.append([bu * 100, fo, fd, umo["fission_density_per_cm3"][1] / fd])
    r.table(["burnup %", "own route", "Ch 24 (used)", "U-Mo 4.9e21 / it"], rows,
            [".0f", ".3e", ".3e", ".2f"])
    r.line("fissions per cm3 of meat; Ch 24 value scaled linearly in burnup")
    ph24 = R("materials24.ualx_phases")
    from c19 import read_kv
    v_leu = (read_kv("companion/ch06/expected/we4_meat.txt", "uranium density in the meat")
             / (ph24["w_UAl3"] * ph24["rho_UAl3"]))
    r.line("the same fissions per cm3 of PARTICLE (end of life)")
    for name, v in (("UAl3, this chapter", v_leu),
                    ("U3Si2, Ch 24", R("ch19.core_estimates")["u3si2_volume_share"])):
        Fp = c24["F"] / v
        r.kv(f"  {name}: share {v:.2f}", Fp, ".2e", "1/cm3")
        r.kv("    second point of the curve over it", umo["fission_density_per_cm3"][1] / Fp, ".1f")
        r.kv("    8e21 over it", 8e21 / Fp, ".1f")
    r.kv("U-Mo/Al fresh -> 4.9e21 (ratio)", umo["k_W_per_mK"][1] / umo["k_W_per_mK"][0], ".3f")
    r.kv("U-Mo/Al fresh -> 6.1e21 (ratio)", umo["k_W_per_mK"][2] / umo["k_W_per_mK"][0], ".3f")
    r.line("meat drop at the spec hot spot vs meat conductivity")
    rows = []
    qs = q3 * prod * p.a
    film = qs / h + qs * p.c / p.kc
    for k in R("ch19.burnup_k_cases"):
        dm = qs * p.a / (2 * k * 100)
        rows.append([k, dm, dm / (dm + film)])
    r.table(["k_m W/cmK", "meat drop K", "share of rise"], rows, [".2f", ".3f", ".4f"])
    r.save("companion/ch19/expected/l_burnup.txt")


def oxide():
    p, q3, prod, h, Tb = base()
    kox, sox = k_oxide()
    r = Report()
    for name, f in (("mean plate", 1.0), ("spec hot spot", prod)):
        qs = q3 * f * p.a
        r.kv(f"{name}: q''", qs * 1e-4, ".2f", "W/cm2")
        r.kv(f"{name}: K per um of oxide", qs * 1e-6 / kox, ".4f", "K/um")
        r.kv(f"{name}: film drop", qs / h, ".2f", "K")
    r.kv("oxide um equal to the film drop, hot", kox / h * 1e6, ".1f", "um")
    r.kv("K per um, -1 sigma k_ox (hot)", q3 * prod * p.a * 1e-6 / (kox + sox), ".4f", "K/um")
    r.kv("K per um, +1 sigma k_ox (hot)", q3 * prod * p.a * 1e-6 / (kox - sox), ".4f", "K/um")
    b = oxide_band()
    r.line("oxide BAND at the hot spot, read from Ch 24 (D-912)")
    r.kv("Ch 24 thermal state: T_s", b["Ts24"], ".2f", "C")
    r.kv("Ch 24 thermal state: q''", b["q24"], ".2f", "W/cm2")
    r.kv("Ch 24 thermal state: h", b["h24"], ".0f", "W/(m2 K)")
    r.kv("Ch 24 mixed (reference) method: T_s", b["Ts_mixed"], ".2f", "C")
    r.kv("  its Griess oxide, 1 cycle", b["mixed"][0], ".2f", "um")
    r.kv("  its Griess oxide, end of life", b["mixed"][1], ".2f", "um")
    r.kv("Griess / Pawel, one cycle", b["cycle"][1] / b["cycle"][0], ".0f")
    r.kv("Griess / Pawel, end of life", b["life"][1] / b["life"][0], ".0f")
    qh = q3 * prod * p.a
    teq = kox / h * 1e6
    rows = [[lab, t, qh * t * 1e-6 / kox, t / teq] for lab, t in oxide_cases()[1:]]
    r.table(["band end", "oxide um", "dT K", "of film"], rows, ["", ".3f", ".2f", ".3f"])
    r.line("dT at this chapter's spec hot spot; 'of film' = oxide R / film R;")
    r.line("'mixed ref.' = Griess at the reference hot-channel method (D-913c)")
    r.save("companion/ch19/expected/l_oxide.txt")


if __name__ == "__main__":
    dispersion()
    burnup()
    oxide()
