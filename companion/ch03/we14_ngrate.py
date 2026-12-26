"""WE 3-13 (A): (n,g) in the HRR flux trap. Capture rate per target atom,
saturation specific activity per gram of the element (carrier-added), the
carrier-free specific activity of the product, and the burn-up of the
target per day, for Cu-63 -> Cu-64 and Lu-176 -> Lu-177; then the highest
activity that a burning Lu-176 target can reach.

Thermal capture only, Westcott convention: rate = g sigma0 phi_W with
phi_W = n v0 = (sqrt(pi)/2) phi_th for a Maxwellian at T0 = 293.6 K; the benchmark trap-average thermal flux (TECDOC-233, BOL LEU);
no epithermal capture, no self-shielding, no target burn-up in the
saturation value. Output: expected/we14_ngrate.txt
"""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, Report

NA = 6.02214076e23
WESTCOTT = math.sqrt(math.pi) / 2.0   # n v0 / (n v_mean), Maxwellian at T0
BARN = 1.0e-24
CASES = [("Cu-63", "Cu-64", "Cu"), ("Lu-176", "Lu-177", "Lu")]


def a_free_g(product: str, element: str) -> float:
    """Bq per gram of loaded element if every atom were the product."""
    lam = math.log(2) / data.half_life(product, "s")
    return lam * NA / data.nuclear()["atomic_weight"][element]["value"]


def trap_flux() -> float:
    """Trap-average thermal flux, BOL LEU (index 4 of the ANL list)."""
    return float(data.reg("hrr_anl.flux_leu_bol")[4])


# [start: solve]
def ng_case(target: str, product: str, element: str, phi: float) -> dict:
    x = data.nuclear()["neutron_xs"]["nuclides"][target]
    sigma = x["sigma_g"]["value"] * x["g_g"]["value"] * BARN     # cm^2
    phi_w = WESTCOTT * phi           # Westcott flux n v0 at T0, n/(cm2 s)
    rate_atom = phi_w * sigma                                    # 1/s
    m_el = data.nuclear()["atomic_weight"][element]["value"]     # g/mol
    atoms_g = NA / m_el * data.abundance(target)     # target atoms per g
    lam = math.log(2) / data.half_life(product, "s")
    # atomic mass of the product itself, as in Chapters 5 and 25
    m_prod = (int(product.split("-")[1])
              + data.mass_excess(product) / data.constant("u_c2_MeV"))
    a_free = lam * NA / m_prod                       # Bq per g of product
    return {"sigma_b": sigma / BARN, "rate_atom": rate_atom,
            "a_sat_g": rate_atom * atoms_g, "a_free_g": a_free,
            "burn_day": rate_atom * 86400.0}


def burning(k: float, lam: float, t: float, theta: float) -> tuple:
    """Target atoms per loaded atom of the element after t seconds, when
    the target burns at the rate k and the product decays with lam:
    product atoms, and their share of the atoms of the element that are
    still there (capture in the product itself is left out)."""
    prod = theta * k / (lam - k) * (math.exp(-k * t) - math.exp(-lam * t))
    left = 1 - theta + theta * math.exp(-k * t) + prod
    return prod, prod / left
# [end: solve]


def main() -> None:
    phi = trap_flux()
    r = Report()
    r.line("(n,g) in the HRR flux trap, thermal capture only")
    r.kv("trap-average thermal flux (BOL)", phi, ".4e", "n/(cm2 s)")
    r.kv("Westcott flux n v0 = (sqrt(pi)/2) phi", WESTCOTT * phi, ".4e",
         "n/(cm2 s)")
    r.line()
    rows = []
    for t, p, el in CASES:
        c = ng_case(t, p, el, phi)
        rows.append([t, c["sigma_b"], c["rate_atom"],
                     c["a_sat_g"] / 1e12, c["a_free_g"] / 1e12,
                     c["a_sat_g"] / c["a_free_g"], c["burn_day"]])
    r.table(["target", "g*sig0 b", "R/atom 1/s", "Asat TBq/g",
             "Afree TBq/g", "ratio", "burn/d"], rows,
            ["s", ".4g", ".3e", ".3g", ".4g", ".2e", ".2e"])
    r.line("Asat: saturation activity per gram of the natural element;")
    r.line("Afree: carrier-free product; burn/d: target atoms used per day")
    r.line()
    k = ng_case("Lu-176", "Lu-177", "Lu", phi)["rate_atom"]
    lam = math.log(2) / data.half_life("Lu-177", "s")
    best = math.log(lam / k) / (lam - k)
    r.line("Lu-177 with the burn-up of Lu-176 (capture in Lu-177 left out)")
    r.kv("most Lu-177 in the target after", best / 86400, ".1f", "d")
    r.kv("atoms Lu-177 per loaded atom Lu-176", burning(k, lam, best, 1.0)[0],
         ".3f")
    r.kv("Lu-176 used by then", 1 - math.exp(-k * best), ".3f")
    r.kv("constant-target formula k/lambda would say", k / lam, ".3f")
    rows = []
    for th in (data.abundance("Lu-176"), 0.8):
        for d in (7.0, best / 86400, 20.0):
            p, s = burning(k, lam, d * 86400, th)
            rows.append([th, d, p, s, p * a_free_g("Lu-177", "Lu") / 1e12])
    r.table(["theta", "days", "per atom loaded", "share of Lu left",
             "TBq per g loaded"], rows,
            [".4f", ".1f", ".4f", ".4f", ".1f"])
    r.save("companion/ch03/expected/we14_ngrate.txt")


if __name__ == "__main__":
    main()
