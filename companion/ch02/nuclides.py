"""Chapter 2 lesson (sec-ch02-b): the PET positron emitters seen by a
scanner -- beta+ yield, positron energies, positron range (data only).

Writes companion/ch02/expected/nuclides.txt and the table fragment
chapters/02/_02-gen-nuclides.qmd.
"""
from __future__ import annotations

import inputs
from inputs import data, PET_NUCLIDES
from homayoun.report import Report
from common import write_fragment


# [start: solve]
def solve():
    me = 1000.0 * data.constant("me_c2_MeV")          # keV per photon
    rows = []
    for n in PET_NUCLIDES:
        d = data.nuc(n)
        h = d["half_life"]
        bp = d["beta_plus"]
        rng = d.get("range_water_mm", {})
        fw = d.get("range_fwhm_mm", {}).get("value")
        rows.append((n, f"{h['value']:g} {h['unit']}", bp["intensity"],
                     bp["mean_keV"], bp["endpoint_keV"], rng.get("mean"),
                     rng.get("max"), fw))
    return me, rows
# [end: solve]


def main():
    me, rows = solve()
    r = Report()
    r.kv("annihilation photon energy m_e c^2", me, ".3f", "keV")
    r.kv("photons per beta+ decay", 2, "d")
    r.line()
    tab = [[n, h, b, em, ex, "-" if m is None else m, "-" if x is None else x,
            "-" if f is None else f] for n, h, b, em, ex, m, x, f in rows]
    r.table(["nuclide", "T1/2", "b+ %", "E_mean", "E_max", "R_mean",
             "R_max", "FWHM"], tab,
            ["s", "s", ".2f", ".0f", ".0f", "", "", ""])
    r.line("energies in keV; ranges in water in mm (Conti 2016: mean, max;")
    r.line("Moses 2011: FWHM)")
    r.save("companion/ch02/expected/nuclides.txt")

    sym = {"min": "دقیقه", "h": "ساعت", "d": "روز", "s": "ثانیه"}
    fa = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")

    def cell(v, spec="g"):
        return "—" if v is None else format(v, spec).translate(fa)

    lines = ["| نوکلئید | نیمه‌عمر | سهم پوزیترون (٪) | انرژی میانگین؛ بیشینه "
             "(کیلوالکترون‌ولت) | برد در آب، میانگین؛ بیشینه (میلی‌متر) | "
             "پهنای کامل در نیمه بیشینه، $r_\\beta$ (میلی‌متر) |",
             "|:--|:--:|:--:|:--:|:--:|:--:|"]
    for n, h, b, em, ex, m, x, f in rows:
        el, mass = n.split("-")
        v, u = h.split()
        lines.append(f"| $^{{{mass}}}\\mathrm{{{el}}}$ | {cell(float(v))} {sym[u]} | "
                     f"{cell(b, '.1f')} | {cell(em, '.0f')}؛ {cell(ex, '.0f')} | "
                     f"{cell(m)}؛ {cell(x)} | {cell(f)} |")
    lines += ["", ": نیمه‌عمر، سهم پوزیترون، انرژی و برد پوزیترون برای ۹ نوکلئید پوزیترون‌زا. "
              "هر چه انرژی پوزیترون بیشتر باشد، برد آن هم بیشتر است. {#tbl-ch02-nuclides}"]
    write_fragment("nuclides", "nuclides.py", lines)


if __name__ == "__main__":
    main()
