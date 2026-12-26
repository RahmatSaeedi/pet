"""WE 18-7: an absolute axial map of the thermal flux in the flux trap from a
relative traverse and one absolute reference foil (A-353), the uncertainty
of the fitted centre and height by refitting noisy copies of the record,
and C/E against Chapter 10's trap value (hand-over: ANL thermal flux, trap
volume average, axial average; axial factor 0.7627).

    python companion/ch18/we7_map.py
"""
import json
import math
import os

import numpy as np

from common import Report, model, save, t18
import l_mapping

CH10 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "ch10", "expected", "trap_flux_handover.json")


def handover(name):
    with open(CH10, encoding="utf-8") as fh:
        d = json.load(fh)
    return float(d["fluxes"][name]["value"])


def main() -> None:
    rep = Report()
    m, h_act, h_ext, z, y, true = l_mapping.record()
    lo, hi, step = m["h_grid_cm"]
    grid = np.arange(lo, hi + step / 2, step)
    phi0, z0, h, rms = model.cosine_fit(z, y, grid)
    zr, pr, ur = m["ref_z_cm"], m["ref_phi_th"], m["ref_u_rel"]
    shape_ref = math.cos(math.pi * (zr - z0) / h)
    scale = pr / (phi0 * shape_ref)          # absolute units per fitted unit
    peak = scale * phi0
    rep.line(f"Fit: phi0 {phi0:.4f}, z0 {z0:.2f} cm, H {h:.2f} cm, rms {rms:.4f}")
    rep.kv("reference foil z_ref", zr, ".1f", "cm")
    rep.kv("reference foil phi_th", pr, ".3e", "1/(cm2 s)")
    rep.kv("fitted shape at z_ref (peak = 1)", shape_ref, ".5f")
    rep.kv("absolute peak phi_th", peak, ".4e", "1/(cm2 s)")
    rep.kv("absolute midplane phi_th", peak * math.cos(math.pi * z0 / h), ".4e", "1/(cm2 s)")
    b = math.pi / h
    half = h_act / 2
    avg = peak * (math.sin(b * (half - z0)) + math.sin(b * (half + z0))) / (b * h_act)
    rep.kv("absolute axial average (active height)", avg, ".4e", "1/(cm2 s)")
    rep.line()
    # Monte Carlo: refit noisy copies of the true shape
    rng = np.random.default_rng(m["mc_seed"])
    fits = []
    for _ in range(m["mc_records"]):
        yy = true * (1 + m["noise_rel"] * rng.standard_normal(len(z)))
        fits.append(model.cosine_fit(z, yy, np.arange(66.0, 86.01, 0.25)))
    fits = np.array(fits)
    rep.line(f"Refits of {m['mc_records']} noisy records (noise {m['noise_rel']*100:.0f} %)")
    rep.kv("z0: mean, sd", f"{fits[:, 1].mean():.2f}, {fits[:, 1].std():.2f}", "", "cm")
    rep.kv("H: mean, sd", f"{fits[:, 2].mean():.2f}, {fits[:, 2].std():.2f}", "", "cm")
    ratio = []
    for f_ in fits:
        bb = math.pi / f_[2]
        ratio.append((math.sin(bb * (half - f_[1])) + math.sin(bb * (half + f_[1])))
                     / (bb * h_act))
    rep.kv("axial avg/peak: mean, sd", f"{np.mean(ratio):.4f}, {np.std(ratio):.4f}")
    rep.line()
    calc_avg = handover("anl.bol.phi_th.trap_vol_avg.axial_avg")
    ax = model.chopped_cosine_ratio(h_act, h_ext)
    rep.line("C/E against Chapter 10 (ANL, BOL, trap volume average)")
    rep.kv("C: axial average phi_th", calc_avg, ".4e", "1/(cm2 s)")
    rep.kv("C: midplane = average / 0.7627", calc_avg / ax, ".4e", "1/(cm2 s)")
    rep.kv("C/E axial average", calc_avg / avg, ".4f")
    rep.kv("C/E midplane", calc_avg / ax / (peak * math.cos(math.pi * z0 / h)), ".4f")
    u_ce = math.sqrt(ur ** 2 + (np.std(ratio) / np.mean(ratio)) ** 2)
    rep.kv("u_rel of E (ref foil and shape)", u_ce * 100, ".2f", "%")
    rows = []
    for zz in (-27.0, -15.0, 0.0, 15.0, 27.0):
        e = peak * math.cos(math.pi * (zz - z0) / h)
        c = calc_avg / ax * math.cos(math.pi * zz / h_ext)
        rows.append([zz, c, e, c / e])
    rep.table(["z cm", "C 1/(cm2 s)", "E 1/(cm2 s)", "C/E"], rows,
              [".1f", ".4e", ".4e", ".4f"])
    save(rep, "we7_map")


if __name__ == "__main__":
    main()
