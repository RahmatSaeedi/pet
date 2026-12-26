"""Lesson of section j (targets and purity): radionuclidic purity of
cyclotron Ga-68 from a natural and from an enriched Zn-68 target, and
how it changes with time after the end of bombardment.

Relative rates theta * integral(sigma dE) with TENDL-2019 cross sections
and a constant stopping power (Ch 29 replaces this by the thick-target
integral). Output: expected/purity_zn.txt
"""
from __future__ import annotations

import common
from common import data, model, Report, R

ZN = ["Zn-64", "Zn-66", "Zn-67", "Zn-68", "Zn-70"]
CHANNELS = [  # (cross-section key, reaction, product)
    ("Zn-68(p,n)Ga-68", R("Zn-68", "p", ["n"], "Ga-68"), "Ga-68"),
    ("Zn-68(p,2n)Ga-67", R("Zn-68", "p", ["n", "n"], "Ga-67"), "Ga-67"),
    ("Zn-67(p,n)Ga-67", R("Zn-67", "p", ["n"], "Ga-67"), "Ga-67"),
    ("Zn-66(p,n)Ga-66", R("Zn-66", "p", ["n"], "Ga-66"), "Ga-66"),
    ("Zn-67(p,2n)Ga-66", R("Zn-67", "p", ["n", "n"], "Ga-66"), "Ga-66"),
]
PRODUCTS = ["Ga-68", "Ga-67", "Ga-66"]


# [start: solve]
def activities(theta: dict, e_in: float, e_out: float, t_irr_h: float,
               t_after_h: float) -> dict:
    """Relative activity of each Ga isotope after t_after_h (h)."""
    a = {p: 0.0 for p in PRODUCTS}
    for key, rx, prod in CHANNELS:
        rate = model.channel_rate(key, rx, theta[rx.target], e_out, e_in)
        th = data.half_life(prod, "h")
        a[prod] += (rate * model.saturation_factor(t_irr_h, th)
                    * model.decay_factor(t_after_h, th))
    return a


def purity(a: dict) -> float:
    """Activity fraction of Ga-68 among the gallium radionuclides."""
    return a["Ga-68"] / sum(a.values())
# [end: solve]


def main() -> None:
    e_in, e_out = data.reg("targets_ch03.zn_window_MeV")
    t_irr = data.reg("targets_ch03.zn_irradiation_h")
    enr = data.reg("targets_ch03.zn68_enrichment")
    natural = {k: data.abundance(k) for k in ZN}
    enriched = model.mixture("Zn-68", enr, ZN)
    r = Report()
    r.line(f"Cyclotron Ga-68: window {e_in:g} -> {e_out:g} MeV, "
           f"irradiation {t_irr:g} h")
    r.line()
    r.table(["isotope", "natural", "enriched"],
            [[k, natural[k], enriched[k]] for k in ZN],
            ["s", ".4f", ".4f"])
    r.line()
    rows = []
    for t in (0.0, 0.5, 1.0, 2.0, 3.0):
        an = activities(natural, e_in, e_out, t_irr, t)
        ae = activities(enriched, e_in, e_out, t_irr, t)
        rows.append([t, purity(an), purity(ae),
                     ae["Ga-67"] / ae["Ga-68"], ae["Ga-66"] / ae["Ga-68"]])
    r.line("Ga-68 activity fraction after EOB; impurity/Ga-68 (enriched)")
    r.table(["t h", "natural", "enriched", "Ga-67/68", "Ga-66/68"], rows,
            [".1f", ".4f", ".5f", ".2e", ".2e"])
    an = activities(natural, e_in, e_out, t_irr, 0.0)
    ae = activities(enriched, e_in, e_out, t_irr, 0.0)
    r.line()
    r.kv("Ga-68 at EOB, enriched/natural", ae["Ga-68"] / an["Ga-68"], ".2f")
    # where the Ga-67 of the enriched target comes from (rates)
    r2 = {}
    for key, rx, prod in CHANNELS:
        if prod == "Ga-67":
            r2[key] = model.channel_rate(key, rx, enriched[rx.target],
                                         e_out, e_in)
    r.kv("Ga-67 share from Zn-68(p,2n), enriched",
         r2["Zn-68(p,2n)Ga-67"] / sum(r2.values()), ".3f")
    r.save("companion/ch03/expected/purity_zn.txt")


if __name__ == "__main__":
    main()
