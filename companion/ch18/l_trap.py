"""Lesson sec-ch18-f-trap: measuring in the flux trap. The radial thermal
shape inside the trap from Chapter 10's two-group interior solution
(eq-ch10 hand-over: kappa1, kappa2, s_r, F, G read from its printed output),
its logarithmic slope and the position error (eq-ch18-pos), the axial slope
of the fitted cosine, and the flux depression caused by a probe through the
trap with Chapter 10's effective cross section (eq-ch10-depression).

    python companion/ch18/l_trap.py
"""
import json
import math
import os
import re

from scipy.special import i0, i1

from common import NA, Report, csv, data, model, molar, save, sigma0

CH10 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "ch10", "expected", "lesson_h_interior.txt")
CH26_HO = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "ch26", "expected", "handover.json")


def ch10_interior():
    """kappa1, kappa2, s_r, F, G and r_t as printed by Chapter 10."""
    txt = open(CH10, encoding="utf-8").read()
    k1, k2 = (float(x) for x in re.search(r"kappa1, kappa2 \.+ ([\d.]+), ([\d.]+)", txt).groups())
    sr = float(re.search(r"s_r \.+ ([\d.]+)", txt).group(1))
    f = float(re.search(r"F = phi1e / I0\(kappa1 r_t\) \.+ ([\d.]+)", txt).group(1))
    g = float(re.search(r"G = .*?\.\. (-?[\d.]+)", txt).group(1))
    rt = float(re.search(r"r_t = ([\d.]+) cm", txt).group(1))
    return k1, k2, sr, f, g, rt


def wire_depressions():
    """Flux depression of the whole trap, in per cent (negative), by a pure
    cobalt wire of 1 mm with Chapter 26's self-shielding factor, and by the
    Al-1%Co wire; the same formulas as main() prints below."""
    rt = ch10_interior()[5]
    load = open(CH10.replace("lesson_h_interior", "lesson_h_load"), encoding="utf-8").read()
    s_eff = float(re.search(r"S_eff \(least squares through 0\) \.+ ([\d.]+)", load).group(1))
    area = math.pi * rt ** 2
    n_co = float(data.reg("materials06.density_Co")) * NA / molar("Co")
    n_al = float(data.reg("materials06.density_Al")) * NA / molar("Al")
    sa_co = n_co * sigma0("Co-59") * 1e-24
    sa_al = n_al * sigma0("Al-27") * 1e-24
    mean = math.sqrt(math.pi) / 2
    with open(CH26_HO, encoding="utf-8") as fh:
        g_wire = float(json.load(fh)["shield.Co_wire_R_0_5_mm.G_th"]["value"])
    a_w = math.pi * 0.05 ** 2
    d_sh = mean * sa_co * g_wire * a_w / area
    d_al = mean * (sa_al + 0.01 * sa_co * 2.699 / 8.9) * a_w / area
    return ((1 / (1 + d_sh / s_eff) - 1) * 100, (1 / (1 + d_al / s_eff) - 1) * 100)


def main() -> None:
    rep = Report()
    k1, k2, sr, F, G, rt = ch10_interior()
    rep.line("Chapter 10 trap interior: phi1 = F I0(k1 r),")
    rep.line("  phi2 = G I0(k2 r) + s_r F I0(k1 r)")
    rep.kv("kappa1, kappa2", f"{k1}, {k2}", "", "1/cm")
    rep.kv("s_r, F, G", f"{sr}, {F}, {G}")
    rep.kv("trap radius r_t", rt, ".3f", "cm")

    def phi2(r):
        return G * i0(k2 * r) + sr * F * i0(k1 * r)

    def dphi2(r):
        return G * k2 * i1(k2 * r) + sr * F * k1 * i1(k1 * r)

    p0 = phi2(0.0)
    rows = []
    for r in (0.0, 1.0, 2.0, 3.0, 4.0, rt):
        p = phi2(r)
        s = dphi2(r) / p
        rows.append([r, p / p0, F * i0(k1 * r) / p, s * 100, s * 0.1 * 100])
    rep.table(["r cm", "phi2/phi2(0)", "phi1/phi2", "slope %/cm", "1 mm err %"], rows,
              [".3f", ".4f", ".4f", ".2f", ".2f"])
    rep.line()
    csv("trap", ["r", "phi2", "ratio"],
        [[r, phi2(r) / p0, F * i0(k1 * r) / phi2(r)]
         for r in [rt * j / 60 for j in range(61)]])
    h = 76.0
    b = math.pi / h
    rep.line("Axial slope of the cosine (H = 76 cm): -B tan(B z)")
    arow = [[z, -b * math.tan(b * z) * 100, -b * math.tan(b * z) * 0.1 * 100]
            for z in (0.0, 10.0, 20.0, 27.0)]
    rep.table(["z cm", "slope %/cm", "1 mm err %"], arow, [".1f", ".2f", ".2f"])
    rep.line()
    # probe perturbation: homogenised absorption over the trap cross section
    load = open(CH10.replace("lesson_h_interior", "lesson_h_load"), encoding="utf-8").read()
    s_eff = float(re.search(r"S_eff \(least squares through 0\) \.+ ([\d.]+)", load).group(1))
    area = math.pi * rt ** 2
    n_co = float(data.reg("materials06.density_Co")) * NA / molar("Co")
    n_al = float(data.reg("materials06.density_Al")) * NA / molar("Al")
    sa_co = n_co * sigma0("Co-59") * 1e-24
    sa_al = n_al * sigma0("Al-27") * 1e-24
    # the trap balance of Chapter 10 (eq-ch10-depression) uses the mean over
    # the Maxwellian, sqrt(pi)/2 times the 2200 m/s value for a 1/v absorber
    mean = math.sqrt(math.pi) / 2
    rep.line(f"Probe through the trap; trap area {area:.2f} cm2, Sigma_eff {s_eff} 1/cm")
    rep.kv("Sigma_a of cobalt metal", sa_co, ".4f", "1/cm")
    rep.kv("Sigma_a of aluminium", sa_al, ".5f", "1/cm")
    rep.kv("Maxwellian mean / 2200 m/s value", mean, ".4f")
    probes = [("Co wire d = 1 mm", sa_co, math.pi * 0.05 ** 2),
              ("Al-1%Co wire d = 1 mm", sa_al + 0.01 * sa_co * 2.699 / 8.9, math.pi * 0.05 ** 2),
              ("Al tube 20 mm, wall 1 mm", sa_al, math.pi * (1.0 ** 2 - 0.9 ** 2))]
    prow = []
    for name, sa, ar in probes:
        d_sig = mean * sa * ar / area
        prow.append([name, sa, ar, d_sig, (1 / (1 + d_sig / s_eff) - 1) * 100])
    rep.table(["probe", "Sigma_a 1/cm", "area cm2", "dSigma 1/cm", "depression %"], prow,
              ["s", ".4f", ".5f", ".3e", ".3f"])
    rep.line()
    # self-shielding inside the pure Co wire: a cylinder, not a plate, so read
    # Chapter 26's thermal factor of the same wire (Maxwellian, 38 C) by name
    with open(CH26_HO, encoding="utf-8") as fh:
        g_wire = float(json.load(fh)["shield.Co_wire_R_0_5_mm.G_th"]["value"])
    rep.line("Pure Co wire d = 1 mm with its own self-shielding")
    rep.kv("G_th of the wire (Chapter 26 hand-over)", g_wire, ".4f")
    d_sh = mean * sa_co * g_wire * math.pi * 0.05 ** 2 / area
    rep.kv("dSigma with self-shielding", d_sh, ".3e", "1/cm")
    rep.kv("depression with self-shielding", (1 / (1 + d_sh / s_eff) - 1) * 100, ".3f", "%")
    rep.kv("plate formula, 1 mm thick (NOT a wire)",
           model.g_thermal_slab(sa_co * mean * 0.1), ".3f")
    # the homogenised formula spreads the wire over the trap; a wire at the
    # centre stands in phi2(0), above the area mean
    n = 400
    rr = [rt * (j + 0.5) / n for j in range(n)]
    mean_phi = sum(phi2(r) * 2 * r * (rt / n) for r in rr) / rt ** 2
    rep.kv("phi2 at the centre / area mean of the trap", p0 / mean_phi, ".3f")
    save(rep, "l_trap")


if __name__ == "__main__":
    main()
