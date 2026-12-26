"""Lesson sec-ch23-b-delayed: Way-Wigner (this chapter's teaching derivation)
against Chapter 22's ENDF/B-VIII.0 summation, read by name (summation.py).
Every percentage names its base and its quantity (D-915): total decay power
or its gamma part.

    python companion/ch23/l_delayed_sum.py
"""
import inspect
import re

from common import Report, fission_energy, model, save
import summation


def main() -> None:
    rows = summation.after_shutdown()
    rep = Report()
    rep.line("Delayed gamma after shutdown, 30 d history: Way-Wigner vs summation")
    rep.line("(fractions of the power-on photon heating; summation = Ch 22;")
    rep.line(" percentages: both as fractions of the same P0; last column: the")
    rep.line(" summation on MeV per fission, x 201.34/198.92)")
    tab = []
    for t in sorted(rows):
        r = rows[t]
        tab.append([t, r["ww_ph"], r["sum_ph_same_P"],
                    100 * (1 - r["ww_ph"] / r["sum_ph_same_P"]),
                    100 * (r["sum_ph_same_P"] / r["ww_ph"] - 1), r["sum_ph"]])
    rep.table(["t s", "WW", "summation", "WW below, %sum", "sum above, %WW", "sum, MeV base"], tab,
              [".0f", ".4f", ".4f", ".1f", ".1f", ".4f"])
    rep.line("TOTAL decay power (beta + gamma), same history")
    tab = []
    for t in sorted(rows):
        r = rows[t]
        tab.append([t, r["ww_tot"], r["sum_tot"], 100 * (1 - r["ww_tot"] / r["sum_tot"])])
    rep.table(["t s", "WW P/P0", "sum P/P0", "WW below, %sum"], tab,
              [".0f", ".5f", ".5f", ".1f"])
    e = fission_energy()
    c_lib = (e["EGD"] + e["EB"]) / e["ER"]          # equilibrium delayed share
    c_ww = inspect.signature(model.way_wigner).parameters["c"].default
    g_const = e["EGD"] / (e["EGD"] + e["EB"])        # this chapter's constant
    m = re.search(r"WW = ([\d.]+) t\^-0.2 \(([\d.]+) beta \+ ([\d.]+) gamma\)",
                  summation._read("l_waywigner_a.txt"))
    g_law = float(m.group(3)) / float(m.group(1))    # the law's own gamma share
    r = rows[60.0]
    g = summation.gamma_share()[60.0]
    tot = r["sum_tot"] / r["ww_tot"]
    rep.kv("at 60 s: total sum/WW", tot, ".3f")
    rep.kv(f"  coefficient part {c_lib:.4f}/{c_ww:.4f}", c_lib / c_ww, ".3f")
    rep.kv("  shape part", tot / (c_lib / c_ww), ".3f")
    rep.kv(f"  gamma share: summation {g:.3f} / {g_const:.4f}", g / g_const, ".3f")
    rep.kv(f"  gamma share: summation / law's {g_law:.3f}", g / g_law, ".3f")
    su = summation.startup()
    rep.kv("start-up, photon heating after 1 min", su["rows"]["1 min"][2], ".3f")
    rep.kv("start-up, photon heating after 1 h", su["rows"]["1 h"][2], ".3f")
    rep.kv("equilibrium delayed gamma / photons", su["share_eq"], ".3f")
    k = summation.base_factor()
    rep.kv("energy base: benchmark 201.34 / deposited MeV per fission", k, ".4f")
    rep.kv("summation at 60 s with P0 as the base (no factor)", rows[60.0]["sum_ph_same_P"], ".4f")
    from l_capture import budget
    rep.kv("equilibrium delayed gamma, MeV per fission (summation)", su["share_eq"] * budget()["photons"], ".2f",
           "MeV")
    rep.kv("EGD, ENDF/B-VIII.0 MT458 (inside the 16.35)", e["EGD"], ".2f", "MeV")
    save(rep, "l_delayed_sum")


if __name__ == "__main__":
    main()
