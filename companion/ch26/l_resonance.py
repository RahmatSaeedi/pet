"""Lessons sec-ch26-e-lump, -e-forms, -e-combined: self-shielding of resonance
capture in a foil, a wire and a pellet. The lump formula of eq-ch26-lump
(integral of phi sigma_c G(E) dE with the first-collision probability of the
body), the narrow-resonance form with sigma_b = 1/(N l), and the combined
thermal + epithermal factor of a body at the four teaching positions.

    python companion/ch26/l_resonance.py
"""
from __future__ import annotations

import math
import sys

import numpy as np

from common import Report, i6, m6, model, save, sigma, spectrum, write_csv
import l_thermal

# read by name: Chapter 10's hand-over (phi_th, ANL) and Chapter 6 (f; trap 23, core 5.4)
POSITIONS = {k: spectrum(k) for k in ("trap", "in-core")}
T_K = 311.15
E_CD = 0.5
E_MIN = 1.0e-5    # eV; a grid from 1 meV drops 0.5 % of the thermal captures and lifts G by 0.002


def curves(nuc: str, t_k: float = T_K, upper: float | None = None):
    r = i6.resonances(nuc)
    top = min(r["upper"] if upper is None else upper, 1.0e4)
    e = m6.log_grid(E_MIN, top, r["rows"], n_dec=200, n_res=300)
    cap, tot = m6.doppler_capture_total(e, r["rows"], r["awr"], r["spin"], t_k, r["radius_fm"])
    return e, cap, cap + scattering(nuc, e, cap, tot), top


def scattering(nuc: str, e, cap, tot):
    """Scattering part of the total. Above the cadmium cut it is what the Chapter 6 routine
    leaves after capture. Below the cut the measured free-atom value is used: the few
    resonances of the file do not fix the potential scattering there."""
    return np.where(e < E_CD, sigma(nuc, "sigma_s_free"), np.maximum(np.asarray(tot, float) - cap, 0.0))


def flux(e, pos: str, t_k: float = T_K):
    phi_th, f = POSITIONS[pos]
    c = m6.composite_spectrum(e, phi_th, f, t_k, 5.0, 1.0e6, lambda x: 1.0)
    return c["total"]


def body_rates(v: dict, pos: str, cache: dict, ret: float = 0.0) -> dict:
    """Thin and shielded per-atom capture rates below and above the cadmium
    cut-off for one teaching body at one position. ret = return number of the body in
    water (eq-ch26-finc), applied to the part below the cut only: a neutron that leaves
    with a resonance energy has lost it before it could come back."""
    nuc = v["nuc"]
    if nuc not in cache:
        cache[nuc] = curves(nuc, upper=1.0e4)
    e, cap, tot, top = cache[nuc]
    ph = flux(e, pos)
    bg = (v.get("bg_a0", 0.0), v.get("bg_s", 0.0))      # other absorbers of the body (Lu pellet)
    th = model.lump_rate_factor(e, ph, cap, tot, v["n"], v["shape"], v["size"], E_MIN, E_CD, *bg, ret)
    ep = model.lump_rate_factor(e, ph, cap, tot, v["n"], v["shape"], v["size"], E_CD, top, *bg)
    return dict(th_thin=th[0], th_shd=th[1], ep_thin=ep[0], ep_shd=ep[1])


def main() -> None:
    bd = l_thermal.bodies()
    cache: dict = {}
    # ---------------------------------------------------------------- lump
    rep = Report()
    r = i6.resonances("Au-197")
    e, cap, tot, top = cache.setdefault("Au-197", curves("Au-197", upper=1e4))
    rep.line("Gold 4.9 eV resonance (ENDF/B-VIII.0 parameters, 38 C Doppler)")
    k = int(np.argmax(cap[(e > 4.0) & (e < 6.0)])) + int(np.argmax(e > 4.0))
    rep.kv("peak capture cross section", cap[k], ".4g", "b")
    rep.kv("peak total cross section", tot[k], ".4g", "b")
    rep.kv("energy of the peak", e[k], ".4f", "eV")
    rep.line()
    rep.line("Foil 25 um: tau(E) = N sigma_t(E) t across the resonance")
    n = bd["Au foil 25 um"]["n"]
    t = 25e-4
    rows = []
    for ev in (4.0, 4.8, 4.9, 5.0, 6.0, 10.0):
        j = int(np.argmin(abs(e - ev)))
        rows.append([e[j], cap[j], tot[j], n * tot[j] * 1e-24 * t,
                     float(model.p_slab(n * tot[j] * 1e-24 * t))])
    rep.table(["E eV", "sigma_c b", "sigma_t b", "tau", "P_c"], rows, [".3f", ".4g", ".4g", ".3f", ".4f"])
    rep.line()
    rep.line("Resonance region 0.5 eV - 10 keV: thin and shielded rate per atom")
    rep.line("flux phi_e/E, trap position (phi_e = phi_th / f)")
    rows = []
    for nm in ("Au foil 25 um", "Au foil 100 um", "Au wire R 0.25 mm"):
        v = bd[nm]
        ph = flux(e, "trap")
        thin, shd = model.lump_rate_factor(e, ph, cap, tot, v["n"], v["shape"], v["size"], E_CD, top)
        # narrow-resonance form with sigma_b = 1/(N l): weight sb/(st + sb)
        sb = 1.0 / (v["n"] * v["l"] * 1e-24)
        w = sb / (tot + sb)
        nr = float(np.trapezoid(ph[(e >= E_CD)] * cap[(e >= E_CD)] * w[(e >= E_CD)], e[(e >= E_CD)])) * 1e-24
        rows.append([nm, sb, thin, shd / thin, nr / thin])
    rep.table(["body", "sigma_b b", "thin 1/s", "G lump", "G NR-Wigner"], rows,
              ["", ".0f", ".4e", ".4f", ".4f"])
    rep.line("sigma_b = 1/(N l): escape cross section per absorber atom")
    rep.line("G NR-Wigner: weight sigma_b/(sigma_t + sigma_b) in the same integral")
    save(rep, "l_lump")

    # ---------------------------------------------------------------- forms
    rep = Report()
    rep.line("Shielding factors G = shielded / thin of capture per atom")
    rep.line(f"flux: Maxwellian at {T_K} K + joined 1/E (Chapter 6), 0.5 eV cut")
    rows = []
    out = {}
    for pos in ("trap", "in-core"):
        for nm in ("Au foil 25 um", "Au foil 100 um", "Au wire R 0.25 mm", "Co wire R 0.5 mm",
                   "Lu2O3 pellet, natural Lu", "Lu2O3 pellet, 80 % Lu-176"):
            v = bd[nm]
            q = body_rates(v, pos, cache)
            out[(pos, nm)] = q
            tot_t = q["th_thin"] + q["ep_thin"]
            tot_s = q["th_shd"] + q["ep_shd"]
            rows.append([pos, nm, q["th_shd"] / q["th_thin"], q["ep_shd"] / q["ep_thin"],
                         q["ep_thin"] / tot_t, tot_s / tot_t])
    rep.table(["position", "body", "G below", "G above", "epi share", "G total"], rows,
              ["", "", ".4f", ".4f", ".3f", ".4f"])
    rep.line("below / above: 0.5 eV cut; epi share = thin epithermal / thin total")
    rep.line("Lu-176: its 0.14 eV resonance lies below the cut (counted in 'below')")
    rep.line("Co: levels up to 10 keV only; above that G is taken as 1 (not counted)")
    save(rep, "l_forms")
    write_csv("forms", ["case", "G_thermal", "G_epi", "G_total"],
              [[i, r_[2], r_[3], r_[5]] for i, r_ in enumerate(rows)])

    # ---------------------------------------------------------------- combined
    rep = Report()
    rep.line("Au foil 100 um: bare and cadmium-covered capture per atom")
    rep.line("(cover: ideal step at 0.5 eV, F_Cd = 1)")
    rows = []
    for pos in ("trap", "in-core"):
        v = bd["Au foil 100 um"]
        q = out.get((pos, "Au foil 100 um")) or body_rates(v, pos, cache)
        thin_bare = q["th_thin"] + q["ep_thin"]
        shd_bare = q["th_shd"] + q["ep_shd"]
        rcd_thin = thin_bare / q["ep_thin"]
        rcd_shd = shd_bare / q["ep_shd"]
        phi_th, f = POSITIONS[pos]
        # the f a user infers from the shielded foil using THIN foil constants
        rows.append([pos, rcd_thin, rcd_shd, 100 * (rcd_shd / rcd_thin - 1.0),
                     q["th_shd"] / q["th_thin"], q["ep_shd"] / q["ep_thin"]])
    rep.table(["position", "R_Cd thin", "R_Cd foil", "change %", "G below", "G above"], rows,
              ["", ".4f", ".4f", "+.1f", ".4f", ".4f"])
    rep.line("R_Cd = (bare rate) / (covered rate); the cover removes the part below")
    rep.line("0.5 eV and does not change the resonance part")
    rep.line()
    rep.line("Cd ratio -> f by the Hogdahl relation f = (R_Cd - 1) Q0, Q0 = I0/sigma_0")
    s0 = sigma("Au-197", "sigma_g")
    i0 = sigma("Au-197", "I_g")
    q0 = i0 / s0
    rep.kv("Q0 = I0 / sigma_0 of Au-197 (Chapter 6 data)", q0, ".3f")
    rows = []
    for pos in ("trap", "in-core"):
        v = bd["Au foil 100 um"]
        q = out.get((pos, "Au foil 100 um")) or body_rates(v, pos, cache)
        r_shd = (q["th_shd"] + q["ep_shd"]) / q["ep_shd"]
        r_thin = (q["th_thin"] + q["ep_thin"]) / q["ep_thin"]
        f_true = POSITIONS[pos][1]
        f_thin = m6.f_from_cd_ratio(r_thin, q0)
        f_shd = m6.f_from_cd_ratio(r_shd, q0)
        rows.append([pos, f_true, f_thin, f_shd, 100 * (f_shd / f_thin - 1.0)])
    rep.table(["position", "f true", "f (thin)", "f (foil)", "foil/thin %"], rows,
              ["", ".1f", ".2f", ".2f", "+.1f"])
    rep.line("f (thin): from the unshielded rates (method check: differs from f true")
    rep.line("by the g factor and the 1/v tail); f (foil): same relation, shielded rates")
    rep.line()
    rep.line("Two-foil linear extrapolation of R_Cd to zero thickness, trap (WE 26-9)")
    q25, q100 = out[("trap", "Au foil 25 um")], out[("trap", "Au foil 100 um")]
    r25 = (q25["th_shd"] + q25["ep_shd"]) / q25["ep_shd"]
    r100 = (q100["th_shd"] + q100["ep_shd"]) / q100["ep_shd"]
    r_thin0 = (q100["th_thin"] + q100["ep_thin"]) / q100["ep_thin"]
    l25, l100 = 2 * 25.0, 2 * 100.0          # mean chord of the slab, um
    slope = (r100 - r25) / (l100 - l25)
    r0 = r25 - slope * l25
    rep.kv("R_Cd 25 um foil (chord 50 um)", r25, ".4f")
    rep.kv("R_Cd 100 um foil (chord 200 um)", r100, ".4f")
    rep.kv("slope", slope, ".5f", "per um of chord")
    rep.kv("extrapolated R_Cd(0)", r0, ".4f")
    rep.kv("R_Cd thin (no self-shielding)", r_thin0, ".4f")
    rep.kv("extrapolation / thin - 1", 100 * (r0 / r_thin0 - 1.0), "+.1f", "% (base: thin value)")
    rep.kv("f inferred from R_Cd(0)", m6.f_from_cd_ratio(r0, q0), ".2f", f"(f true {POSITIONS['trap'][1]:.1f})")
    save(rep, "l_combined")


if __name__ == "__main__":
    main()
