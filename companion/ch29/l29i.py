"""How far a few results depend on what the chapter had to assume, and the
small hand sums printed in the lessons: the curve between a threshold and the
first table point, the remainder of the enriched zinc, the spread of energy
behind the degrader, the published Ga-68 runs, carrier, foil temperature,
yield per watt (expected/l_near.txt, l_hand.txt)."""
from __future__ import annotations

import math

import numpy as np

import c29 as c
import l29b as B
import l29c as C
import l29d as D
import l29f as F
import l29g as G
import setup29 as s
import t29chan as ch
import thermal as T
from setup29 import Report, Rg, data, m


# --------------------------------------- the curve just above a threshold
def sig_curved(el: str, n: float):
    """sigma(p,2n) with ((E-Eth)/(E1-Eth))^n between the threshold and the
    first table point E1 above it, instead of the straight line (n = 1)."""
    key, rx, _ = c.CH[el]["p2n"]
    th = m.threshold(key, rx)
    xs, ys = m.sigma(key, rx)
    e1, y1 = next((x, y) for x, y in zip(xs, ys) if x > th + 1e-9 and y > 0)

    def f(e: float) -> float:
        if e <= th:
            return 0.0
        if e < e1:
            return y1 * ((e - th) / (e1 - th)) ** n
        return m.sigma_at(e, key, rx)
    return f, th, e1, y1


def near(el: str, n: float, w=None) -> dict:
    """Entrance energy of the rule and competing atoms per product atom."""
    f, th, e1, y1 = sig_curved(el, n)
    k, rx, _ = c.CH[el]["main"]
    ei = m.e_in_rule(f, lambda e: m.sigma_at(e, k, rx), s.RULE["m_max"])
    a, b = w or s.windows()[el]
    eg, sg = m.grid(el)
    top = np.array([f(float(e)) for e in eg]) / sg
    return {"th": th, "e1": e1, "y1": y1, "E_in": ei,
            "atoms": m._integral(eg, top, b, a)
            / m.yield_integral(k, el, b, a, rx)}


# ------------------------------------------------- energy behind aluminium
def straggling(e_out: float) -> float:
    """Standard deviation (MeV) of the energy after aluminium that slows
    18 MeV to e_out: Bohr's 0.157 Z/A MeV2 per g/cm2, each step enlarged by
    [S(e_out)/S(E)]^2 on the way to the exit."""
    e, sp = m.grid("Al")
    k = (e >= e_out) & (e <= s.E0)
    y = 0.157 * 13 / 26.98 / sp[k] * (m.S_at(e_out, "Al") / sp[k]) ** 2
    return math.sqrt(float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(e[k]))))


def spread_effect(el: str) -> tuple[float, float, float]:
    """(sigma, competing atoms, product) with the entrance energy spread,
    over the values at one energy; the layer keeps its thickness."""
    ei, eo = s.windows()[el]
    sg = straggling(ei)
    rt = m.rho_t(ei, eo, el)
    k, p = c.CH[el]["main"], c.CH[el]["p2n"]
    tot = [0.0, 0.0]
    xs = np.linspace(-3, 3, 25)
    wt = np.exp(-xs ** 2 / 2)
    wt /= wt.sum()
    for x, w in zip(xs, wt):
        a = ei + x * sg
        b = m.energy_after(a, rt, el)
        tot[0] += w * m.yield_integral(p[0], el, b, a, p[1])
        tot[1] += w * m.yield_integral(k[0], el, b, a, k[1])
    return sg, tot[0] / m.yield_integral(p[0], el, eo, ei, p[1]), \
        tot[1] / m.yield_integral(k[0], el, eo, ei, k[1])


# ------------------------------------------------------------ Ga-68 cases
def remainder(th: dict) -> dict:
    return D.case("Zn", theta=th)


def published() -> list:
    """The runs of Thisgaard et al. 2021: 13.0 MeV, Zn-68 0.982, layers that
    almost stop the beam, 35 minutes to the end of the separation."""
    th = m.M3.mixture("Zn-68", 0.982, m.ZN_ISO)
    eo = m.threshold(*c.ZN["main"][:2])
    out = []
    for t in (0.5, 2.0):
        x = D.case("Zn", (13.0, eo), i=80.0, t_irr=t, wait=35 / 60, theta=th)
        out.append((t, 100 * x["R"]["Ga-66"], 100 * x["R"]["Ga-67"],
                    100 * (1 - x["el"])))
    return out


def save_near() -> None:
    r = Report().line("(p,2n) between threshold and first table point as "
                      "(E - Eth)^n;")
    r.line("competing atoms per product atom made")
    for el in ("Ni", "Zn", "Y"):
        v = near(el, 1)
        r.line(f"{el}: threshold {v['th']:.2f}, first point {v['e1']:g} MeV, "
               f"{v['y1']:.1f} mb")
        for n in (1, 1.5, 2, 3):
            a, b = near(el, n), near(el, n, s.CH3W[el])
            r.line(f"   n {n:<3g}: E_in {a['E_in']:.2f}  rule "
                   f"{a['atoms']:.4f}  {s.CH3W[el][0]:g}->{s.CH3W[el][1]:g} "
                   f"{b['atoms']:.4f}  ratio {b['atoms'] / a['atoms']:.1f}")
    r.line("energy spread behind the degrader (sigma, MeV), its effect on")
    r.line("competing atoms and on the product")
    for el in ("Ni", "Zn", "Y"):
        a = spread_effect(el)
        r.line(f"   {el}: {a[0]:.2f}  x{a[1]:.2f}  x{a[2]:.3f}")
    r.line("Ga-68, 3 h: the 2 % that is not Zn-68 shared in another way")
    base = {k: v for k, v in s.THETA["Zn"].items()}
    odd = {"Zn-68": .98, "Zn-67": .015, "Zn-66": .003, "Zn-64": .002}
    for name, th in (("natural proportion", base), ("Zn-67 rich", odd)):
        x = remainder(th)
        r.line(f"   {name}: Zn-66 {th['Zn-66']:.4f} Zn-67 {th['Zn-67']:.4f}")
        r.line(f"      R66 {x['R']['Ga-66']:.2e} R67 {x['R']['Ga-67']:.2e} "
               f"purity {x['el']:.4f}")
    for w in ((12.1, 7.8), (10.0, 6.8)):
        x = D.case("Zn", w, theta=odd)
        r.line(f"      {w[0]:g}->{w[1]:g}: R66 {x['R']['Ga-66']:.2e} "
               f"R67 {x['R']['Ga-67']:.2e}")
    w = s.windows(m_max=0.30)["Zn"]
    x = D.case("Zn", w)
    r.line(f"   ceiling 0.30: {w[0]:g}->{w[1]:g} R66 {x['R']['Ga-66']:.2e} "
           f"R67 {x['R']['Ga-67']:.2e}")
    r.line("published runs, 13.0 MeV, 0.982, 35 min after the end of")
    r.line("bombardment (per cent of the activity)")
    for t, a, b, tot in published():
        r.line(f"   {t:g} h: Ga-66 {a:.3f} Ga-67 {b:.3f} together {tot:.3f}")
    r.line("   measured together: 0.029 to 0.15 (Thisgaard et al. 2021)")
    r.save("companion/ch29/expected/l_near.txt")


# --------------------------------------------------------- small hand sums
def carrier() -> dict:
    """Cu-64 made in a run, and one part per million of copper in the
    nickel: atoms and molar activity."""
    x = D.case("Ni")
    lam = math.log(2) / data.half_life("Cu-64", "s")
    n64 = x["EOB"] * 1e9 / lam
    mg = G.target_mass_mg("Ni")["plated"]
    cold = mg * 1e-3 * 1e-6 / data.nuclear()["atomic_weight"]["Cu"]["value"] \
        * m.NA
    pure = lam * m.NA / 1e9 / 1e6                       # GBq per umol
    r1 = x["rates"]["Cu-63"] / x["Y"]
    x12 = D.case("Ni", (12.0, 9.0))
    r12 = x12["rates"]["Cu-63"] / x12["Y"]
    return {"Cu-64 atoms": n64, "Cu-64 ug": n64 * 64 / m.NA * 1e6,
            "atoms of 1 ppm copper": cold, "per Cu-64 atom": cold / n64,
            "over the Cu-63 made": cold / n64 / r1,
            "GBq/umol, no carrier": pure, "GBq/umol, rule": pure / (1 + r1),
            "GBq/umol, 12->9": pure / (1 + r12),
            "GBq/umol, rule + 1 ppm": pure / (1 + r1 + cold / n64)}


def foil() -> dict:
    """First foil: vacuum on one face, helium on the other."""
    f = B.foils()
    h = Rg("target29.helium_h")
    q = f["P foil1 W"] / (s.AREA * 1e-4)
    mg = s.foil_mass() * s.AREA * 1e3
    cp = Rg("target29.specific_heat")["Cu"] / 1e3   # J/(g K), copper again
    return {"mean flux W/m2": q, "mean over helium K": q / h,
            "axis over helium K": s.FB * q / h, "mass under the spot mg": mg,
            "no helium, mean K/s": f["P foil1 W"] / (mg * 1e-3 * cp)}


def per_watt() -> list:
    """Water target: saturation yield per uA and per kW at the energy that
    enters the water."""
    return [(e, m.sat_per_uA(C.f18_yield(e)),
             m.sat_per_uA(C.f18_yield(e)) / e * 1e3)
            for e in (8, 10, 11, 12, 13, 14, s.e_target())]


def psat_hand(t_c: float) -> float:
    """Clausius-Clapeyron with a constant latent heat, from 100 C."""
    b = 2257.0 * 18.015 / 8.314
    return 1.01325 * math.exp(b * (1 / 373.15 - 1 / (t_c + 273.15)))


def lower_end() -> list:
    """Nickel from 10.9 MeV downwards in 1 MeV steps: sigma/S, running
    trapezoid sum, share of the sum down to the last row."""
    k, rx, _ = c.NI["main"]
    es = [10.9 - i for i in range(9)]
    g = [m.sigma_at(e, k, rx) / m.S_at(e, "Ni") for e in es]
    t = [0.0]
    for a, b in zip(g[:-1], g[1:]):
        t.append(t[-1] + (a + b) / 2)
    return [(e, m.sigma_at(e, k, rx), m.S_at(e, "Ni"), y, z, z / t[-1])
            for e, y, z in zip(es, g, t)]


def cells(mat: str) -> dict:
    """The four-cell plate: conductances and temperatures (K over water)."""
    z = F.zn_case()
    k, h, dx, dz = s.K[mat], z["h"], .005, .001
    gx, gz = k * dz / dx, k * dx / dz
    gb = 1 / (dz / (2 * k * dx) + 1 / (h * dx))
    q = z["q_tot_peak"] * dx
    a = np.array([[gz + gx + gb, -gx, -gz, 0], [-gx, gz + gx + gb, 0, -gz],
                  [-gz, 0, gz + gx, -gx], [0, -gz, -gx, gz + gx]])
    t = np.linalg.solve(a, [0, 0, q, 0])
    up = z["q_tot_peak"] * dz / 2 / k
    return {"gx": gx, "gz": gz, "gb": gb, "q": q, "T1": t[0], "T2": t[1],
            "T3": t[2], "T4": t[3], "half cell": up, "surface": t[2] + up,
            "to water": gb * (t[0] + t[1])}


def save_hand() -> None:
    r = Report().line("Cu-64 of one run and copper that was there before")
    for k, v in carrier().items():
        r.kv(k, v, ".3g")
    r.line("First window foil at 50 uA (helium coefficient: teaching value)")
    for k, v in foil().items():
        r.kv(k, v, ".4g")
    r.line("Water target: MeV on the water, GBq/uA, GBq/kW (saturation)")
    for e, a, b in per_watt():
        r.line(f"   {e:5.2f}  {a:.2f}  {b:.0f}")
    y = m.thick_yield("O-18(p,n)F-18", "water", .97 / s.M_H2O, s.E_LOW_W, 17,
                      s.RX_F18)
    r.kv("ceiling at 17 MeV, enrichment 0.97, GBq/uA", m.sat_per_uA(y), ".3g")
    n = 45.5e9 * data.half_life("F-18", "s") / math.log(2)
    r.kv("atoms in 45.5 GBq of F-18", n, ".3g")
    r.kv("   ng", n * 18 / m.NA * 1e9, ".3g")
    tw = C.wall()["T water C"]
    r.kv("hand saturation pressure at the water temperature, bar",
         psat_hand(tw), ".3g")
    r.kv("   IAPWS-IF97", T.p_sat_bar(tw), ".3g")
    x = m.S_at(s.e_target(), "water") * s.FB * s.I_F18 / s.AREA
    r.kv("entrance: seconds from 30 C to 214 C", (tw - 30) * C.C_W / x, ".3g")
    r.line("Range in nitrogen, g/cm2")
    for e in (5, 6, 7.4, 8, 10, 12, s.e_target()):
        r.line(f"   {e:5.2f} MeV  {m.csda(e, 'N2'):.3f}")
    r.line("Nickel, lower end by hand: E, sigma, S, sigma/S, sum, share")
    for a in lower_end():
        r.line(f"   {a[0]:5.1f} {a[1]:6.1f} {a[2]:5.1f} {a[3]:5.1f} "
               f"{a[4]:5.1f} {a[5]:.3f}")
    k = c.NI["main"]
    f = m.yield_integral(k[0], "Ni", 6.0, 10.9, k[1]) / \
        m.yield_integral(k[0], "Ni", 6.9, 10.9, k[1])
    r.kv("nickel to 6.0 instead of 6.9 MeV: mass x",
         m.rho_t(10.9, 6.0, "Ni") / m.rho_t(10.9, 6.9, "Ni"), ".3f")
    r.kv("   yield x", f, ".3f")
    for mat in ("Cu", "Nb"):
        v = [f"{a} {b:.1f}" for a, b in cells(mat).items()]
        r.line(mat + ": " + "  ".join(v[:4])).line("    " + "  ".join(v[4:7]))
        r.line("    " + v[7])
    r.kv("Gaussian beam outside the layer (1.5 x the spot)", math.exp(-3),
         ".3f")
    r.kv("   on the outer third of the layer", math.exp(-2) - math.exp(-3),
         ".3f")
    r.kv("   outside the 12 mm water chamber",
         math.exp(-2 * (s.LC["diameter_mm"] / s.SPOT_MM) ** 2), ".3f")
    cN = G.cost("Ni")
    r.kv("recovery cost at which nickel recovery stops paying, EUR",
         cN["no_recovery"] * cN["r"], ".0f")
    r.save("companion/ch29/expected/l_hand.txt")


if __name__ == "__main__":
    save_near()
    save_hand()
