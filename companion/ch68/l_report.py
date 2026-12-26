r"""What a published report says about the same things (NUREG/CR-3474, 1984; read as page images 2026-12-24).
Its activities are CALCULATIONS for a power reactor; its trace contents are measurements."""
import math

import common as c
import inventory as inv
import plan

TB = c.A("nureg3474")
SH = TB["shroud_Ci_g"]
X, EU, CO, H3 = (TB[k] for k in ("bioshield_depth_cm", "bioshield_Eu152_Ci_g", "bioshield_Co60_Ci_g", "bioshield_H3_Ci_g"))


def tail(y):
    return (X[3] - X[2]) / math.log(y[2] / y[3])


def ratios():
    """Activity ratios in 304L steel at shutdown: ours (cobalt set to the report's mean) and the report's."""
    g = inv.component("grid")
    k = TB["co_mean_ppm"] / inv.IMP["co_wppm_304L"]
    co = g["Co-60"] * k
    return [("Fe-55 / Co-60", g["Fe-55"] / co, SH["Fe-55"] / SH["Co-60"]), ("Ni-63 / Co-60", g["Ni-63"] / co, SH["Ni-63"] / SH["Co-60"]),
            ("Ni-59 / Ni-63", g["Ni-59"] / g["Ni-63"], SH["Ni-59"] / SH["Ni-63"])]


YEAR_NB = math.log2(SH["Co-60"] / SH["Nb-94"]) * c.half_a("Co-60")

if __name__ == "__main__":
    r = c.Report()
    r.line("NUREG/CR-3474 beside this chapter")
    r.kv("cobalt in eight 304 steels: min, mean, max", f"{TB['co_min_ppm']:g}, {TB['co_mean_ppm']:g}, {TB['co_max_ppm']:g}", "", "ppm")
    r.kv("  max / min", TB["co_max_ppm"] / TB["co_min_ppm"], ".1f")
    r.kv("  this in years of waiting for Co-60", math.log2(TB["co_max_ppm"] / TB["co_min_ppm"]) * c.half_a("Co-60"), ".1f", "a")
    r.line()
    r.table(["ratio in steel", "ours", "report", "ours/report"], [[a, b, d, b / d] for a, b, d in ratios()], ["s", ".4g", ".4g", ".3f"])
    r.kv("Co-60 falls to Nb-94 of the same steel after", YEAR_NB, ".1f", "a")
    r.line()
    r.kv("Eu-152 1/e length, 24 to 55 cm", tail(EU), ".2f", "cm")
    r.kv("Co-60 1/e length, 24 to 55 cm", tail(CO), ".2f", "cm")
    r.kv("Eu-152 at 10 cm over the face", EU[1] / EU[0], ".2f")
    r.kv("H-3 over Eu-152 at the face", H3[0] / EU[0], ".1f")
    r.kv("H-3 share of our sum of ratios (reference 100)", H3[0] / plan.REF["H-3"] / (EU[0] + CO[0] + H3[0] / plan.REF["H-3"]), ".3f")
    for h in ("0.005", "0.01", "0.015", "0.022"):
        r.kv(f"Chapter 33: 1/Sigma_R, hydrogen {h}", 1.0 / c.ho(33, f"removal.concrete.sigma_R.H_{h}wt"), ".2f", "cm")
    r.kv("base of this chapter", plan.CONC_RELAX["base"], ".1f", "cm")
    c.save(r, "l_report")
