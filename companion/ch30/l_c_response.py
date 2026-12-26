"""Lesson sec-ch30-c-response: response K_x = I/A of ten nuclides in the
teaching chamber (eq-ch30-K-resp) and the reading R = A K_x / K_s with the
setting of another nuclide (eq-ch30-read).

    python companion/ch30/l_c_response.py
"""
import common as c
import lib_c as lc
from common import Report

NUCS = ["F-18", "Ga-68", "Cu-64", "Zr-89", "Tc-99m", "Lu-177", "Mo-99",
        "Co-57", "Cs-137", "Sr-85"]
SETS = ["Tc-99m", "F-18", "Co-57"]
SAVE = "companion/ch30/expected/l_c_response.txt"


def main() -> None:
    rep = Report()
    ks = {n: lc.k_resp(n) for n in NUCS}
    rep.line("Response K = I/A and reading/true activity R/A for a setting")
    rep.line("(R/A = K_x / K_set; teaching chamber, source at the centre)")
    rep.line()
    heads = ["nuclide", "K pA/MBq"] + [f"set {s}" for s in SETS]
    rows = []
    for n in NUCS:
        rows.append([n, ks[n]] + [ks[n] / ks[s] for s in SETS])
    rep.table(heads, rows, ["s", ".4f", ".3f", ".3f", ".3f"])
    rep.line()
    rep.kv("setting factor 1/K, Tc-99m", 1.0 / ks["Tc-99m"], ".4f", "MBq/pA")
    rep.kv("setting factor 1/K, F-18", 1.0 / ks["F-18"], ".4f", "MBq/pA")
    a = 370.0
    rep.kv("F-18 370 MBq, current", ks["F-18"] * a, ".1f", "pA")
    rep.kv("  shown with the Tc-99m setting", ks["F-18"] * a / ks["Tc-99m"], ".1f", "MBq")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
