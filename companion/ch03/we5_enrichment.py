"""WE 3-5 (A): natural vs enriched Ni-64 targets for Cu-64: the effect of
target isotopic enrichment on the Cu-64 yield and on the radionuclidic
impurities (copper isotopes that no chemistry removes, and cobalt and
nickel isotopes that it can).

Relative rates theta * integral(sigma dE), TENDL-2019 cross sections, a
constant stopping power over the window (Ch 29 replaces this by the
thick-target integral). Outputs: expected/we5_enrichment.txt,
diagrams/data/ch03-ni-impurity.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, write_csv, R

NI = ["Ni-58", "Ni-60", "Ni-61", "Ni-62", "Ni-64"]
CHANNELS = [  # (cross-section key, reaction giving the threshold, product)
    ("Ni-64(p,n)Cu-64", R("Ni-64", "p", ["n"], "Cu-64"), "Cu-64"),
    ("Ni-60(p,n)Cu-60", R("Ni-60", "p", ["n"], "Cu-60"), "Cu-60"),
    ("Ni-61(p,n)Cu-61", R("Ni-61", "p", ["n"], "Cu-61"), "Cu-61"),
    ("Ni-62(p,2n)Cu-61", R("Ni-62", "p", ["n", "n"], "Cu-61"), "Cu-61"),
    ("Ni-62(p,n)Cu-62", R("Ni-62", "p", ["n"], "Cu-62"), "Cu-62"),
    ("Ni-64(p,a)Co-61", R("Ni-64", "p", ["a"], "Co-61"), "Co-61"),
    ("Ni-58(p,x)Ni-57", R("Ni-58", "p", ["d"], "Ni-57"), "Ni-57"),
    ("Ni-58(p,x)Co-55", R("Ni-58", "p", ["a"], "Co-55"), "Co-55"),
    ("Ni-58(p,x)Co-56", R("Ni-58", "p", ["h"], "Co-56"), "Co-56"),
    ("Ni-58(p,x)Co-57", R("Ni-58", "p", ["p", "p"], "Co-57"), "Co-57"),
    ("Ni-60(p,x)Co-57", R("Ni-60", "p", ["a"], "Co-57"), "Co-57"),
]
PRODUCTS = ["Cu-64", "Cu-60", "Cu-61", "Cu-62", "Co-61", "Ni-57",
            "Co-55", "Co-56", "Co-57"]
CARRIER = ("Ni-64(p,2n)Cu-63", R("Ni-64", "p", ["n", "n"], "Cu-63"))


# [start: solve]
def rates(theta: dict, e_in: float, e_out: float) -> dict:
    """Relative production rate of every product (mb MeV units)."""
    out = {p: 0.0 for p in PRODUCTS}
    for key, rx, prod in CHANNELS:
        out[prod] += model.channel_rate(key, rx, theta[rx.target],
                                        e_out, e_in)
    return out


def activities(rate: dict, t_irr_h: float, t_after_h: float) -> dict:
    """Relative activity: R (1 - exp(-lambda t_irr)) exp(-lambda t)."""
    a = {}
    for p, rr in rate.items():
        th = data.half_life(p, "h")
        a[p] = (rr * model.saturation_factor(t_irr_h, th)
                * model.decay_factor(t_after_h, th))
    return a


def copper_purity(a: dict) -> float:
    """Cu-64 share of the copper radioactivity (isotopic impurities)."""
    cu = [p for p in a if p.startswith("Cu-")]
    return a["Cu-64"] / sum(a[p] for p in cu)
# [end: solve]


def main() -> None:
    e_in, e_out = data.reg("targets_ch03.ni_window_MeV")
    t_irr = data.reg("targets_ch03.ni_irradiation_h")
    t_wait = data.reg("targets_ch03.ni_wait_h")
    enr = data.reg("targets_ch03.ni64_enrichment")
    targets = {"natural": {k: data.abundance(k) for k in NI},
               "enriched": model.mixture("Ni-64", enr, NI)}
    r = Report()
    r.line(f"Ni target, window {e_in:g} -> {e_out:g} MeV, irradiation "
           f"{t_irr:g} h, comparison {t_wait:g} h after EOB")
    r.line()
    r.table(["isotope", "natural", "enriched"],
            [[k, targets["natural"][k], targets["enriched"][k]] for k in NI],
            ["s", ".5f", ".5f"])
    r.line()
    r.line(f"Window integrals I = integral(sigma dE), {e_in:g} -> {e_out:g} "
           "MeV, and saturation factors S")
    rows = []
    for key, rx, prod in CHANNELS:
        i_w = model.channel_rate(key, rx, 1.0, e_out, e_in)
        if i_w >= 0.05:
            rows.append([key, i_w, model.saturation_factor(
                t_irr, data.half_life(prod, "h"))])
    r.table(["channel", "I mb MeV", "S"], rows, ["s", ".1f", ".4f"])
    r.line()
    res = {}
    for name, th in targets.items():
        rt = rates(th, e_in, e_out)
        res[name] = (rt, activities(rt, t_irr, 0.0),
                     activities(rt, t_irr, t_wait))
    rows = []
    for p in PRODUCTS:
        row = [p, data.half_life(p, "h")]
        for name in targets:
            a0 = res[name][1]
            row.append(a0[p] / a0["Cu-64"])
        rows.append(row)
    r.line("Activity at EOB relative to Cu-64")
    r.table(["product", "T1/2 h", "natural", "enriched"], rows,
            ["s", ".4g", ".3e", ".3e"])
    r.line()
    for name in targets:
        r.kv(f"Cu-64 purity among Cu, {name}, EOB",
             copper_purity(res[name][1]), ".5f")
        r.kv(f"Cu-64 purity among Cu, {name}, +{t_wait:g} h",
             copper_purity(res[name][2]), ".5f")
    red = rows[PRODUCTS.index("Co-55")]
    r.kv("Co-55/Cu-64 reduction by enrichment", red[2] / red[3], ".0f")
    gain = res["enriched"][0]["Cu-64"] / res["natural"][0]["Cu-64"]
    r.kv("Cu-64 rate, enriched / natural", gain, ".1f")
    key, rx = CARRIER
    for name, th in targets.items():
        r63 = model.channel_rate(key, rx, th["Ni-64"], e_out, e_in)
        r64 = res[name][0]["Cu-64"]
        lam_t = 0.6931471805599453 * t_irr / data.half_life("Cu-64", "h")
        n64 = r64 * (1 - 2.718281828459045 ** -lam_t) / lam_t
        r.kv(f"stable Cu-63 atoms per Cu-64 atom, {name}", r63 / n64,
             ".4f")
    r.line()
    r.line("Sensitivity to the Ni-64 enrichment (same window and times)")
    sens = []
    for e in (0.90, 0.95, 0.99):
        th = model.mixture("Ni-64", e, NI)
        rt = rates(th, e_in, e_out)
        sens.append([e, rt["Cu-64"] / res["natural"][0]["Cu-64"],
                     copper_purity(activities(rt, t_irr, 0.0)),
                     copper_purity(activities(rt, t_irr, t_wait))])
    r.table(["theta64", "rate/natural", "purity EOB",
             f"purity +{t_wait:g} h"], sens, [".2f", ".1f", ".4f", ".5f"])
    r.save("companion/ch03/expected/we5_enrichment.txt")
    # figure ch03-growth: activity / saturation activity during a 2 h
    # irradiation and after it, Cu-64 and Cu-60
    grow = []
    for k in range(0, 121):
        t = 0.05 * k
        row = [t]
        for nuc in ("Cu-64", "Cu-60"):
            th = data.half_life(nuc, "h")
            if t <= t_irr:
                row.append(model.saturation_factor(t, th))
            else:
                row.append(model.saturation_factor(t_irr, th)
                           * model.decay_factor(t - t_irr, th))
        grow.append(row)
    write_csv("diagrams/data/ch03-growth.csv", ["t", "cu64", "cu60"], grow)
    write_csv("diagrams/data/ch03-ni-impurity.csv",
              ["k", "natural", "enriched"],
              [[i + 1, x[2], x[3]] for i, x in enumerate(
                  [y for y in rows if y[0] != "Cu-64" and y[2] > 0])])


if __name__ == "__main__":
    main()
