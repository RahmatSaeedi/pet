"""WE 9-7 (M): reading the six factors from a published neutron balance.
ANL neutron inventories of the HEU and LEU benchmark cores at end of life
(TECDOC-233 F-1 Table 12; normalised to one neutron absorbed or leaked):
leakage, absorption shares, eta of the fuel, and k = sum(nu F) set beside
the ANL k_eff (Table 10). Thermal nu-bar of U-235 (ENDF/B-VIII.0), Pu-239
and Pu-241 (IAEA standards 2017); U-236, U-238, Pu-240, Pu-242 fissions
are fast and take nu of U-238 at 2 MeV (A-170)."""
from __future__ import annotations

from common import data, nu235, nu238_fast, reg
from homayoun.report import Report

ROWS = ["Al", "Xe-135", "Sm-149", "U-235", "U-236", "U-238", "Pu-239", "Pu-240",
        "Pu-241", "Pu-242", "FPE", "FPT", "H", "O", "non-fuel H2O", "graphite",
        "leakage"]
FISS = ["U-235", "U-236", "U-238", "Pu-239", "Pu-240", "Pu-241", "Pu-242"]


def nu_table():
    lat = data.nuclear()["lattice_ch09"]
    n8 = nu238_fast()
    return {"U-235": nu235(), "U-236": n8, "U-238": n8, "Pu-240": n8, "Pu-242": n8,
            "Pu-239": float(lat["Pu-239"]["nu_bar_thermal"]["value"]),
            "Pu-241": float(lat["Pu-241"]["nu_bar_thermal"]["value"])}


# [start: solve]
def solve():
    nu = nu_table()
    out = {}
    for fu, kkey in (("heu", "hrr_lattice.keff_heu_eol"),
                     ("leu", "hrr_anl.keff_leu_eol")):
        a = dict(zip(ROWS, reg(f"hrr_lattice.inventory_{fu}_eol_abs")))
        f = dict(zip(FISS, reg(f"hrr_lattice.inventory_{fu}_eol_fis")))
        prod = sum(nu[n] * f[n] for n in FISS)
        fuel = sum(a[n] for n in ("U-235", "U-236", "U-238", "Pu-239",
                                  "Pu-240", "Pu-241", "Pu-242"))
        total = sum(a.values())
        absorbed = total - a["leakage"]
        out[fu] = {"P_NL": 1.0 - a["leakage"], "fuel": fuel,
                   "f_core": fuel / absorbed, "eta": prod / fuel,
                   "poisons": a["Xe-135"] + a["Sm-149"] + a["FPE"] + a["FPT"],
                   "structure": a["Al"], "water_in": a["H"] + a["O"],
                   "water_out": a["non-fuel H2O"], "graphite": a["graphite"],
                   "pu": a["Pu-239"] + a["Pu-240"] + a["Pu-241"] + a["Pu-242"],
                   "u8": a["U-238"], "total": total, "k": prod,
                   "k_anl": reg(kkey)}
    return nu, out
# [end: solve]


def main():
    nu, out = solve()
    r = Report()
    keys = [("sum of all rows", "total"), ("leakage complement P_NL", "P_NL"),
            ("absorbed in fuel nuclides", "fuel"),
            ("  of which U-238", "u8"), ("  of which Pu isotopes", "pu"),
            ("absorbed in Xe, Sm, lumped FP", "poisons"),
            ("absorbed in Al", "structure"), ("H2O in fuel elements", "water_in"),
            ("H2O outside (trap, reflector)", "water_out"),
            ("graphite", "graphite"), ("fuel share of absorptions", "f_core"),
            ("eta of the fuel (nu F / A_fuel)", "eta"),
            ("k = sum nu F", "k"), ("ANL k_eff (Table 10)", "k_anl")]
    r.table(["quantity", "HEU EOL", "LEU EOL"],
            [[n, out["heu"][k], out["leu"][k]] for n, k in keys],
            ["s", ".5f", ".5f"])
    r.line()
    r.kv("HEU: k - k_ANL", out["heu"]["k"] - out["heu"]["k_anl"], "+.5f")
    r.kv("LEU: k - k_ANL", out["leu"]["k"] - out["leu"]["k_anl"], "+.5f")
    r.save("companion/ch09/expected/we7_inventory.txt")


if __name__ == "__main__":
    main()
