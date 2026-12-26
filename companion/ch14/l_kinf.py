"""Lessons sec-ch14-f-kinf and sec-ch14-f-lrm: the ANL k_inf(B) table read
as reactivity, the EOL neutron balance read as "where the neutrons go",
and the two straight-line fits of the linear reactivity model (A-262).

Writes expected/l_kinf.txt, expected/l_lrm.txt and diagrams/data/
ch14-kinf.csv.
"""
from __future__ import annotations

import common as c
from common import data, model
import lib_cfh as L
from homayoun.report import Report, write_csv


def balance_groups() -> dict:
    bal = c.anl_balance_eol()
    a = bal["abs"]
    groups = {
        "fissile U-235": a["U-235"],
        "fissile Pu-239 + Pu-241": a["Pu-239"] + a["Pu-241"],
        "fertile U-238": a["U-238"],
        "Xe-135": a["Xe-135"],
        "Sm-149": a["Sm-149"],
        "lumped fission products": a["FPE"] + a["FPT"],
        "U-236, Pu-240, Pu-242": a["U-236"] + a["Pu-240"] + a["Pu-242"],
        "aluminium": a["Al"],
        "water (H, O, non-fuel water)": a["H"] + a["O"] + a["non-fuel H2O"],
        "graphite": a["graphite"],
        "leakage": a["leakage"],
    }
    f = bal["fis"]
    nu = {"U-235": c.nu_u235(), "Pu-239": c.nu_of("Pu-239"),
          "Pu-241": c.nu_of("Pu-241"),
          "U-238": float(c.ND["lattice_ch09"]["U-238"]["nu_bar_2MeV"]
                         ["value"])}
    prod = {k: nu[k] * f[k] for k in nu}
    return dict(groups=groups, total=sum(groups.values()), fis=f, prod=prod,
                prod_tot=sum(prod.values()))


def main():
    bs, ks = c.kinf_table()
    r = Report()
    r.line("ANL EPRI-CELL k_inf of the LEU cell vs burnup (row 0: no Xe, Sm)")
    rows = []
    for i, (b, k) in enumerate(zip(bs, ks)):
        rho = model.rho(k)
        drho = 1e5 * (rho - model.rho(ks[i - 1])) if i else 0.0
        rows.append([b, k, 1e5 * rho, drho])
    r.table(["B %", "k_inf", "rho_inf pcm", "step pcm"], rows,
            [".0f", ".5f", ".0f", ".0f"])
    slope_510 = (ks[1] - ks[2]) / 5.0
    k0_510 = ks[1] + 5.0 * slope_510
    r.kv("slope 5-10 % (per %)", slope_510, ".5f")
    r.kv("k_inf at 0 % on the 5-10 % line", k0_510, ".5f")
    r.kv("first-step jump (Xe, Sm, early FP)",
         1e5 * (model.rho(ks[0]) - model.rho(k0_510)), ".0f", "pcm")
    r.line()
    g = balance_groups()
    r.line("ANL LEU EOL neutron balance (per absorbed-or-leaked neutron)")
    for k, v in g["groups"].items():
        r.kv(k, v, ".5f")
    r.kv("sum", g["total"], ".5f")
    a = c.anl_balance_eol()["abs"]
    r.kv("  water in the fuel cells (H, O)", a["H"] + a["O"], ".5f")
    r.kv("  non-fuel water (trap, gaps, refl.)", a["non-fuel H2O"], ".5f")
    r.kv("lost outside the fuel cells",
         a["non-fuel H2O"] + a["graphite"] + a["leakage"], ".5f")
    r.line("  (= non-fuel water + graphite + leakage)")
    r.line("Production nu x fissions (per lost neutron)")
    for k, v in g["prod"].items():
        r.kv(f"  {k} (nu {v / g['fis'][k]:.4f})", v, ".5f")
    r.kv("total production = k (estimate)", g["prod_tot"], ".5f")
    r.kv("ANL keff EOL", c.anl_keff("eol"), ".5f")
    pu = g["prod"]["Pu-239"] + g["prod"]["Pu-241"]
    r.kv("Pu share of production", pu / g["prod_tot"], ".4f")
    poison = (g["groups"]["Xe-135"] + g["groups"]["Sm-149"]
              + g["groups"]["lumped fission products"]
              + g["groups"]["U-236, Pu-240, Pu-242"])
    r.kv("all burnup poisons (share of losses)", poison, ".5f")
    r.save("companion/ch14/expected/l_kinf.txt")

    lo, hi = data.reg("ch14.lrm_settings")["fit_range_pct"]
    fit = L.kinf_fit(lo, hi)
    r = Report()
    r.line(f"Linear reactivity model: least-squares lines over {lo:.0f}-"
           f"{hi:.0f} %")
    r.kv("k form: k0", fit["k0"], ".5f")
    r.kv("k form: a (per %)", fit["a"], ".6f")
    r.kv("max residual of the k fit", fit["res_k"], ".5f")
    r.kv("rho form: rho0", fit["rho0"], ".5f")
    r.kv("rho form: slope A (per %)", fit["A"], ".6f")
    r.kv("max residual of the rho fit", fit["res_r"], ".5f")
    rows = []
    for b, k, rho in zip(fit["b"], fit["k"], fit["rho"]):
        rows.append([b, k, k - (fit["k0"] - fit["a"] * b),
                     1e5 * (rho - (fit["rho0"] - fit["A"] * b))])
    r.table(["B %", "k_inf", "k resid", "rho resid pcm"], rows,
            [".0f", ".5f", "+.5f", "+.0f"])
    r.kv("rho0 - rho_inf(0 %): Xe+Sm step", 1e5 * (model.rho(ks[0]) -
         fit["rho0"]), ".0f", "pcm")
    r.save("companion/ch14/expected/l_lrm.txt")

    csv = [[b, k, fit["k0"] - fit["a"] * b] for b, k in zip(bs, ks)]
    write_csv("diagrams/data/ch14-kinf.csv", ["B", "kinf", "kfit"], csv)


if __name__ == "__main__":
    main()
