"""Lesson e: activation of solid materials at a position, per gram of element.
R = phi_th (sigma_g + I_g / f) per atom (Hogdahl form, alpha = 0, Chapter 6)."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
nx = data.nuclear()["neutron_xs"]["nuclides"]
aw = data.nuclear()["atomic_weight"]
phi = c.ho(26, "position.graphite_row.phi_th")
f = c.ho(26, "position.graphite_row.f")
T = float(data.reg("ch31.allocation")["cycle_fpd"]) * 86400.0
r.kv("position: graphite row, phi_th (Ch 26)", phi, ".3e", "n/(cm2 s)")
r.kv("  tag of phi_th in Ch 26", c.ho_tag(26, "position.graphite_row.phi_th"))
r.kv("  f (Ch 26)", f, ".1f")
r.kv("irradiation time, one cycle", T / 86400, ".2f", "d")
cases = [("Co", "Co-59", 1.0, "Co-60", "steel trace"),
         ("Mn", "Mn-55", 1.0, "Mn-56", "steel, Al alloy"),
         ("Al", "Al-27", 1.0, "Al-28", "structure"),
         ("Cu", "Cu-63", data.abundance("Cu-63"), "Cu-64", "wire, busbar")]
rows = []
rows2 = []
# [start: loop]
for el, tgt, th, prod, use in cases:
    sg = nx[tgt]["sigma_g"]["value"]
    Ig = nx[tgt]["I_g"]["value"]
    Rr = phi * (sg + Ig / f) * 1e-24
    atoms_g = m.N_A * th / aw[el]["value"]
    lam = c.lam(prod)
    Asat = atoms_g * Rr                      # Bq/g of element, saturated
    Aeoc = Asat * (1 - math.exp(-lam * T))
    G = c.gamma_K(prod)
    k0 = Aeoc / 1e6 * G
    k30 = k0 * math.exp(-lam * 30 * 86400)
    rows.append([prod, sg, Ig, Rr, Asat, Aeoc])
    rows2.append([prod, c.nuc()[prod]["half_life_s"] / 86400, G, k0, k30])
# [end: loop]
r.line()
r.table(["product", "sigma_g b", "I_g b", "R /s", "A_sat Bq/g", "A_EOC Bq/g"],
        rows, ["", ".4g", ".4g", ".3e", ".3e", ".3e"])
r.line()
r.table(["product", "T1/2 d", "Gamma_K", "uGy/h per g EOC", "after 30 d"],
        rows2, ["", ".5g", ".4f", ".3e", ".3e"])
r.line("per gram of the ELEMENT; kerma = A (MBq) x Gamma_K at 1 m, point source")
r.line()
# a bolt of plain steel: four nuclides, four half-lives (A-630); Mn-54 needs the FAST flux (A-633)
bolt = c.reg("bolt")
fe = data.nuclear()["fe58_ng"]
ff = c.reg("bolt_fast_flux")
SIG54 = data.nuclear()["dosimetry_ch18"]["sacs_u235_mb"]["Fe-54(n,p)Mn-54"]["value"] * 1e-27   # cm2, fission spectrum
# [start: bolt]


def bolt_kerma(t, fast=None):
    """Air kerma rate at 1 m (uGy/h) of the bolt, t seconds after it leaves
    the graphite row, for Mn-56, Fe-59, Mn-54 and Co-60. `fast`: fission-
    equivalent fast flux (1/(cm2 s)) that makes Mn-54; default A-633."""
    g = bolt["mass_g"]
    out = {}
    for prod, w, th, el, sg, Ig in (
            ("Mn-56", bolt["w_Mn"], 1.0, "Mn", nx["Mn-55"]["sigma_g"]["value"], nx["Mn-55"]["I_g"]["value"]),
            ("Fe-59", bolt["w_Fe"], fe["abundance"]["value"], "Fe", fe["sigma_a_b"]["value"], 0.0),
            ("Co-60", bolt["w_Co"], 1.0, "Co", nx["Co-59"]["sigma_g"]["value"], nx["Co-59"]["I_g"]["value"])):
        lam = c.lam(prod)
        R = phi * (sg + Ig / f) * 1e-24
        A = g * w * th * m.N_A / aw[el]["value"] * R * (1 - math.exp(-lam * T)) * math.exp(-lam * t)
        out[prod] = A / 1e6 * c.gamma_K(prod)
    A54 = (bolt["mass_g"] * bolt["w_Fe"] * data.abundance("Fe-54") * m.N_A / aw["Fe"]["value"]
           * (ff["central"] if fast is None else fast) * SIG54)
    l54 = c.lam("Mn-54")
    out["Mn-54"] = A54 * (1 - math.exp(-l54 * T)) * math.exp(-l54 * t) / 1e6 * c.gamma_K("Mn-54")
    return out
# [end: bolt]


d = 86400.0
rows = []
for lab, t in (("0", 0.0), ("1 d", d), ("7 d", 7 * d), ("30 d", 30 * d), ("180 d", 180 * d),
               ("1 a", 365.25 * d), ("5.27 a", 5.27 * 365.25 * d), ("30 a", 30 * 365.25 * d)):
    k = bolt_kerma(t)
    rows.append([lab, k["Mn-56"], k["Fe-59"], k["Mn-54"], k["Co-60"], sum(k.values())])
r.line("the 10 g bolt: uGy/h at 1 m against the time since it came out")
r.table(["after", "Mn-56", "Fe-59", "Mn-54", "Co-60", "sum"], rows, ["", ".3e", ".3e", ".3e", ".3e", ".4e"])
r.line()
r.kv("Mn-54 activity at exit", bolt_kerma(0.0)["Mn-54"] / c.gamma_K("Mn-54"), ".0f", "MBq")
r.kv("saturation factor of Mn-54, one cycle", 1 - math.exp(-c.lam("Mn-54") * T), ".4f")
r.kv("Gamma_K of Mn-54", c.gamma_K("Mn-54"), ".4f", "uGy m2/(MBq h)")
r.line("Mn-54 against the fission-equivalent fast flux of the place, at 1 a")
rows = []
for x in [ff["band"][0], ff["central"], ff["band"][1]]:
    k = bolt_kerma(365.25 * d, x)
    rows.append([x, k["Mn-54"], sum(k.values()), k["Co-60"] / sum(k.values())])
r.table(["fast flux", "Mn-54 uGy/h", "bolt uGy/h", "Co-60 share"], rows, [".1e", ".1f", ".1f", ".3f"])
if __name__ == "__main__":
    r.save(c.out("l_e_struct"))
