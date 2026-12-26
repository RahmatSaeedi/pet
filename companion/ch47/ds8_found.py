"""DS-VIII task 4: the footing step, the buried tank and the waters."""
from __future__ import annotations

import ds8_lib as L


def bearing(e: float = 0.0) -> dict:
    """Factor of safety of the design strip of Chapter 47 with eccentricity e, three N_gamma."""
    c47, m47 = L.load(47, "common"), L.load(47, "model")
    Ls, F = c47.R("soil_layers"), c47.R("footing")
    B, D, Q = F["B_m"], F["depth_m"], F["column_kN_per_m"]
    gm, gs = m47.layer_gamma(Ls, 0, False), m47.layer_gamma(Ls, 0, True)
    Be = m47.meyerhof_width(B, e)
    g = m47.gamma_eff_water(gm, gs, Ls["z_water_m"] - D, Be)

    def fs(Ng):
        return (gm * D * L.val(47, "bearing.Nq_phi30") + 0.5 * g * Be * Ng) * Be / Q

    ng = {"upper": L.val(47, "bearing.Ngamma_phi30_upper_bound"), "none": L.R("gt.field_test")["Ng30_exact"]}
    return {k: fs(v) for k, v in ng.items()}


def waters() -> dict:
    net, design = L.fire_net(), L.val(47, "firewater.retention_design_m3")
    p = L.R("ch46.pool")
    pool = 2 * p["half_length_m"] * p["width_m"] * p["depth_m"]
    leak = L.val(46, "leakage.reference_wall.litres_per_day_per_metre_of_crack") / 1000
    round_ = 2 * (2 * p["half_length_m"] + p["width_m"])
    return dict(net=net, design=design, pool=pool, wrong=design + pool, scenario=(net + pool) * design / net,
                per_day=leak * round_, days=pool / (leak * round_), round=round_)


def main():
    rep = L.Report()
    f, t, w, cl = L.footing(), L.tank(), waters(), L.classes()
    rep.line("DS-VIII task 4: force on the footing against elastic answer")
    rep.kv("weight of the three-storey model", f["W"], ".1f", "kN")
    rep.kv("base shear over weight, per g of ground", f["per_g"], ".3f")
    rep.kv("same at the 475 a level", f["elastic475"], ".4f")
    rep.kv("force coefficient of the footing", f["kh"], ".4f")
    rep.kv("ratio", f["elastic475"] / f["kh"], ".3f")
    for n, c in cl.items():
        rep.line(f"  {n}  shear/weight {f['per_g'] * c['a']:.3f}   e = 2 m x that = {2 * f['per_g'] * c['a']:.3f} m")
    rep.kv("e of the footing; B/6; B/2", f"{f['e']:.3f}; {f['B'] / 6:.3f}; {f['B'] / 2:.3f}", "", "m")
    q0 = f["Q"] / f["B"]
    rep.kv("pressure at the two edges; mean", f"{q0 * (1 + 6 * f['e'] / f['B']):.0f}, {q0 * (1 - 6 * f['e'] / f['B']):.0f}; {q0:.0f}", "", "kPa")
    c = L.classes()["SC-D"]["a"]
    a4 = L.val(42, "seismic.pga_475_a")
    rep.kv("SC-D building over footing", f["per_g"] * c / f["kh"], ".2f")
    rep.kv("  = level x half x building", f"{c / a4:.2f} x {f['half']:.0f} x {f['per_g']:.2f}")
    b0, b1 = bearing(), bearing(f["e"])
    rep.kv("strip, N_gamma upper bound: e = 0, e", f"{b0['upper']:.3f}, {b1['upper']:.3f}")
    rep.kv("strip, N_gamma no surcharge: e = 0, e", f"{b0['none']:.3f}, {b1['none']:.3f}")
    rep.line()
    rep.line("buried empty tank")
    rep.kv("weight, uplift at the flood level", f"{t['W']:.1f}, {t['U']:.1f}", "", "kN")
    rep.kv("factor: flood level, water at 2 m", f"{t['f0']:.4f}, {t['f2']:.4f}")
    rep.kv("rise of the water that uses the margin", t["rise"], ".3f", "m")
    rep.kv("same as pressure under the base", t["dp"], ".2f", "kPa")
    rep.kv("k_v* if the uplift stays constant", 1 - 1 / t["f0"], ".5f")
    rep.kv("same, water at 2 m", 1 - 1 / t["f2"], ".3f")
    rep.line("class    k_v   uplift constant: flood, 2 m    water lighter too: flood, 2 m")
    for n, c in cl.items():
        k = L.KV * c["a"]
        rep.line(f"{n} {k:7.3f} {L.flotation(t['f0'], k, False):16.4f} {L.flotation(t['f2'], k, False):7.3f}"
                 f" {L.flotation(t['f0'], k, True):22.4f} {L.flotation(t['f2'], k, True):7.3f}")
    rep.line()
    rep.line("waters")
    rep.kv("fire and rain, net; with 20 percent", f"{w['net']:.1f}; {w['design']:.1f}", "", "m3")
    rep.kv("pool of Chapter 46", w["pool"], ".0f", "m3")
    rep.kv("design + pool (two bases)", w["wrong"], ".0f", "m3")
    rep.kv("one scenario, one margin", w["scenario"], ".0f", "m3")
    rep.kv("first crack along the foot, 28 m", w["per_day"], ".2f", "m3/day")
    rep.kv("pool volume over that", w["days"], ".0f", "days")
    L.save("ds8_found", rep)


if __name__ == "__main__":
    main()
