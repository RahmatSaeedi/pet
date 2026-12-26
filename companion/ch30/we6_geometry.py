"""WE 30-6: a chamber set up with a 5 mL vial reads a 2 mL syringe: the
geometry/container correction factor, and what a wrong factor costs.

    python companion/ch30/we6_geometry.py
"""
import lib_c as lc
from common import Report, save, t30

Z_BOTTOM = 8.0     # cm, liquid bottom on the tall teaching holder


def main() -> None:
    cc = t30("container")
    rep = Report()
    # [start: geo]
    k_ref = lc.k_column("F-18", Z_BOTTOM, 5.0, cc["vial_radius_cm"])
    k_syr = lc.k_column("F-18", Z_BOTTOM, 2.0, cc["syringe_radius_cm"])
    factor = k_ref / k_syr            # multiply the reading by this
    # [end: geo]
    rep.kv("K vial 5 mL (calibration geometry)", k_ref, ".4f", "pA/MBq")
    rep.kv("K syringe 2 mL", k_syr, ".4f", "pA/MBq")
    rep.kv("reading / true, syringe", k_syr / k_ref, ".4f", "")
    rep.kv("correction factor K_ref/K_syr", factor, ".4f", "")
    r = 300.0
    rep.kv("reading 300 MBq corrected", r * factor, ".1f", "MBq")
    rep.kv("error if the factor is omitted", 1.0 / factor - 1.0, "+.4f", "")
    for v in (0.5, 1.0, 2.0, 5.0):
        rep.kv(f"factor for syringe {v} mL", k_ref / lc.k_column("F-18", Z_BOTTOM, v, cc["syringe_radius_cm"]), ".4f", "")
    save(rep, "we6")


if __name__ == "__main__":
    main()
