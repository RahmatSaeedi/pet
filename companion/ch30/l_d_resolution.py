"""Lesson sec-ch30-d-resolution: why HPGe and NaI(Tl) peaks differ in width.

    python companion/ch30/l_d_resolution.py
"""
import calib as k
import common as c
import lib_d as d
import model as m
from common import Report


def main() -> None:
    rep = Report()
    dp = c.qc()["detector_physics"]
    fano, w = dp["fano_ge"]["value"], dp["w_ge_eV"]["value"]
    noise = k.hp()["noise_fwhm_keV"]
    f662 = c.t30("nai")["fwhm_662_pct"] / 100.0
    rep.line("HPGe: carriers and the Fano width at 661.657 keV")
    n = d.carriers(661.657, w)
    rep.kv("pairs n = E / w", n, ".0f")
    rep.kv("sigma_n (Poisson) sqrt(n)", n ** 0.5, ".1f")
    rep.kv("sigma_n (Fano) sqrt(F n)", (fano * n) ** 0.5, ".1f")
    rep.kv("relative sigma, Fano", (fano * n) ** 0.5 / n, ".3e")
    rep.kv("FWHM statistical", d.fano_fwhm_kev(661.657, fano, w), ".4f", "keV")
    rep.kv("FWHM total (noise 1.0 keV)", k.fwhm_hpge(661.657), ".4f", "keV")
    rep.kv("sigma = FWHM / 2.3548", m.sigma_from_fwhm(k.fwhm_hpge(661.657)),
           ".4f", "keV")
    rep.line()
    rep.line("Width of the line, keV (F = 0.10; NaI 7 % at 662 keV)")
    rows = []
    for nm, e in [("Am-241", 59.5409), ("Co-57", 122.061), ("Lu-177", 208.366),
                  ("Cs-137", 661.657), ("Co-60", 1332.492)]:
        h, a = k.fwhm_hpge(e), m.nai_fwhm(e, f662)
        rows.append([nm, e, h, a, a / h, a / e * 100])
    rep.table(["line", "E", "HPGe", "NaI", "NaI/HPGe", "NaI %"], rows,
              ["s", ".1f", ".3f", ".2f", ".1f", ".2f"])
    rep.line()
    rep.line("Range of the Fano factor at 1332.492 keV (statistical part)")
    for f in (0.06, 0.10, 0.13):
        rep.kv(f"F = {f:.2f}  FWHM total", m.hpge_fwhm(1332.492, f, w, noise),
               ".3f", "keV")
    rep.line()
    npe = d.nai_photoelectrons(f662)
    rep.kv("NaI photoelectrons at 662 keV", npe, ".0f")
    rep.kv("HPGe pairs / NaI photoelectrons", n / npe, ".0f")
    rep.line()
    rep.line("Dip between two lines (valley / lower peak; 1.00 = no dip)")
    pairs = [("Lu 208.37 / 228.48", 208.3662, 228.4838, 55.4 / 35.9),
             ("Na 1274.5 / Co 1332.5", 1274.537, 1332.492, 1.0),
             ("Co 1173.2 / 1332.5", 1173.228, 1332.492, 1.0)]
    rows = []
    for nm, e1, e2, r in pairs:
        em = 0.5 * (e1 + e2)
        fh, fa = k.fwhm_hpge(em), m.nai_fwhm(em, f662)
        rows.append([nm, e2 - e1, fh, d.doublet_valley(e2 - e1, fh, r),
                     fa, d.doublet_valley(e2 - e1, fa, r)])
    rep.table(["pair", "sep", "FWHM_Ge", "dip_Ge", "FWHM_NaI", "dip_NaI"],
              rows, ["s", ".1f", ".2f", ".3f", ".1f", ".3f"])
    rep.save("companion/ch30/expected/l_d_resolution.txt")


if __name__ == "__main__":
    main()
