"""Lessons sec-ch23-f-gas, -f-radiation, -f-expansion: the gas gap of the
teaching capsule. Mean free path from viscosity (eq-ch23-mfp), Kennard's
temperature-jump distance (eq-ch23-jump), h_gas (eq-ch23-hgas) for He, Ar,
N2; radiation across the gap (eq-ch23-hrad); thermal expansion and the
fixed-point iteration (eq-ch23-gap-exp).

    python companion/ch23/l_gap.py
"""
import contextlib
import io
import math

from common import Report, d23, data, model, prop, save, t23, write_csv
import capsule
from l_source import sources


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    base = capsule.chain("TeO2", src=src)
    rep = Report()
    t_k = 500.0
    rep.line(f"Gas in the gap at {t_k:.0f} K and 1 bar (NIST WebBook)")
    rows = []
    for gas in ("He", "Ar", "N2"):
        g = d23()["gases"]
        i = list(g["T_K"]).index(t_k)
        rho = 1.0e5 * capsule.gas_molar(gas) / (model.R_GAS * t_k)
        mu = capsule.gas_mu(gas, t_k)
        lam = model.mean_free_path_visc(mu, rho, t_k, capsule.gas_molar(gas))
        kg = capsule.gas_k(gas, t_k)
        jump = model.jump_distance(kg, t_k, 1.0e5, capsule.gas_molar(gas), capsule.accommodation(gas),
                                   capsule.gas_gamma(gas))
        rows.append([gas, kg, mu * 1e6, model.mean_speed(t_k, capsule.gas_molar(gas)), lam * 1e6,
                     capsule.accommodation(gas), jump * 1e6])
    rep.table(["gas", "k W/mK", "mu uPa s", "vbar m/s", "lambda um", "a", "g um"], rows,
              ["", ".4f", ".2f", ".0f", ".4f", ".2f", ".3f"])
    save(rep, "l_gas")
    rep = Report()
    rep.line("Gas-gap conductance h = k/(delta + 2g), 500 K, 1 bar")
    rows = []
    for gas in ("He", "Ar", "N2"):
        kg = capsule.gas_k(gas, t_k)
        g = model.jump_distance(kg, t_k, 1.0e5, capsule.gas_molar(gas), capsule.accommodation(gas),
                                capsule.gas_gamma(gas))
        for dmm in (0.01, 0.05, 0.2):
            d = dmm / 1000.0
            rows.append([gas, dmm * 1000, model.h_gas(kg, d, 0.0, 0.0), model.h_gas(kg, d, g, g)])
    rep.table(["gas", "delta um", "k/delta", "k/(delta+2g)"], rows, ["", ".0f", ".0f", ".0f"])
    save(rep, "l_hgas")
    rep = Report()
    surf = t23("surfaces")
    e = model.eps_effective(surf["eps_oxide"], surf["eps_al_wall"], base["r_t"], base["r_i"])
    rep.line("Radiation across the gap (TeO2 eps 0.8 to Al eps 0.1)")
    rep.kv("effective emissivity", e, ".4f")
    for t1, t2 in ((60.7, 45.0), (300.0, 50.0), (600.0, 100.0)):
        rep.kv(f"h_rad, {t1:.0f} C -> {t2:.0f} C", model.h_radiation(e, t1 + 273.15, t2 + 273.15), ".3f",
               "W/(m2 K)")
    rep.kv("linear 4 sigma e Tm^3 at 600/100", model.h_radiation_linear(e, 350 + 273.15), ".3f", "W/(m2 K)")
    rep.kv("h_gas (base He, chain)", base["gap"]["h_gas"], ".1f", "W/(m2 K)")
    rep.kv("h_rad (base, chain)", base["gap"]["h_rad"], ".3f", "W/(m2 K)")
    # radiation only (gap without gas): solve sigma e (T1^4 - T2^4) = q''(R)
    qpp = base["q1"] / (2 * math.pi * base["r_t"])
    t2 = base["t_wi"] + 273.15
    t1 = (qpp / (model.SIGMA_SB * e) + t2 ** 4) ** 0.25
    rep.kv("radiation only: q'' at the target surface", qpp / 1e3, ".2f", "kW/m2")
    rep.kv("radiation only: target surface", t1 - 273.15, ".0f", "C")
    rep.kv("radiation only: gap drop", t1 - t2, ".0f", "K")
    # Eucken relation kappa = (9 gamma - 5)/4 mu c_v for helium at 500 K
    cv = model.R_GAS / ((5 / 3 - 1) * capsule.gas_molar("He"))
    rep.kv("He: Eucken (9g-5)/4 mu c_v at 500 K", (9 * 5 / 3 - 5) / 4 * capsule.gas_mu("He", 500.0) * cv,
           ".4f", "W/(m K)")
    rep.kv("He: NIST kappa at 500 K", capsule.gas_k("He", 500.0), ".4f", "W/(m K)")
    save(rep, "l_radiation")
    rep = Report()
    cap = t23("capsule")
    r = base["r_t"]
    tp = data.reg("ch23.target_props")
    a_t = float(tp["TeO2"]["alpha_L"])
    a_w = prop("Al6061", "alpha_L")
    rep.line("Thermal expansion of target and can (TeO2, He)")
    rep.kv("alpha target, alpha Al wall", f"{a_t:.2e} {a_w:.2e}", "", "1/K")
    rep.kv("cold gap (assembled at 20 C)", float(cap["gap_mm"]) * 1000, ".1f", "um")
    t_avg = base["t_s"] + 0.5 * (base["t_c"] - base["t_s"])
    tw = 0.5 * (base["t_wi"] + base["t_wo"])
    rep.kv("target mean T, wall mean T (no exp.)", f"{t_avg:.1f} {tw:.1f}", "", "C")
    rep.kv("target growth a R dT", a_t * r * (t_avg - 20) * 1e6, ".2f", "um")
    rep.kv("wall bore growth a R_i dT", a_w * (r + float(cap["gap_mm"]) / 1000) * (tw - 20) * 1e6, ".2f", "um")
    rows = []
    for gas in ("He", "Ar"):
        for gmm in (0.02, 0.05):
            c0 = capsule.chain("TeO2", gas=gas, gap_mm=gmm, src=src)
            c1 = capsule.chain("TeO2", gas=gas, gap_mm=gmm, src=src, expansion=True)
            rows.append([gas, gmm * 1000, c1["delta"] * 1e6, c0["t_c"], c1["t_c"]])
    rep.table(["gas", "cold um", "hot um", "T_c fixed C", "T_c expanding C"], rows,
              ["", ".0f", ".2f", ".1f", ".1f"])
    save(rep, "l_expansion")
    # iteration history, Ar 50 um, by hand-style fixed point
    rep = Report()
    rep.line("Fixed-point iteration of the hot gap (Ar, cold 50 um), undamped")
    d0 = 50e-6
    d = d0
    for k in range(6):
        c = capsule.chain("TeO2", gas="Ar", gap_mm=d * 1000, src=src)
        t_avg = c["t_s"] + 0.5 * (c["t_c"] - c["t_s"])
        tw = 0.5 * (c["t_wi"] + c["t_wo"])
        d_new = model.gap_after_expansion(d0, r, a_t, t_avg - 20, r + d0, a_w, tw - 20)
        rep.line(f"step {k}: gap {d*1e6:8.4f} um  T_s {c['t_s']:7.2f} C  T_c {c['t_c']:7.2f} C  "
                 f"-> {d_new*1e6:8.4f} um")
        d = d_new
    save(rep, "l_iteration")
    gaps = [0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2]
    rows = []
    for gmm in gaps:
        rows.append([gmm * 1000] + [capsule.chain("TeO2", gas=g, gap_mm=gmm, src=src)["t_c"]
                                    for g in ("He", "Ar", "N2")])
    write_csv("gap", ["delta_um", "He", "Ar", "N2"], rows)
    rows = []                                             # the chapter's drawing of h against the width
    for gmm in (2, 5, 10, 20, 30, 50, 75, 100, 150, 200):
        r_ = [gmm]
        for gas in ("He", "Ar"):
            kg = capsule.gas_k(gas, t_k)
            g = model.jump_distance(kg, t_k, 1.0e5, capsule.gas_molar(gas), capsule.accommodation(gas),
                                    capsule.gas_gamma(gas))
            r_ += [model.h_gas(kg, gmm * 1e-6, 0, 0), model.h_gas(kg, gmm * 1e-6, g, g)]
        rows.append(r_)
    write_csv("hgas", ["delta_um", "He0", "He", "Ar0", "Ar"], rows)
    # the hot-gap map d -> F(d) for argon (staircase drawing)
    rows = []
    for dum in range(30, 61, 2):
        c = capsule.chain("TeO2", gas="Ar", gap_mm=dum / 1000, src=src)
        t_avg = 0.5 * (c["t_s"] + c["t_c"])
        tw = 0.5 * (c["t_wi"] + c["t_wo"])
        rows.append([dum, model.gap_after_expansion(d0, r, a_t, t_avg - 20, r + d0, a_w, tw - 20) * 1e6])
    write_csv("hotgap", ["d", "F"], rows)


if __name__ == "__main__":
    main()
