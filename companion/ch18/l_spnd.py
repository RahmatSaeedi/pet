"""Lesson sec-ch18-c-spnd: rhodium self-powered detector - sensitivity,
emitter burnup and the delayed step response (eq-ch18-spnd-ode,
eq-ch18-spnd-step, eq-ch18-spnd-sens).

    python companion/ch18/l_spnd.py
"""
import math

import numpy as np

from common import (NA, YEAR_S, Report, csv, data, lam, model, save, sigma0,
                    t18)


def rhodium() -> "model.Rhodium":
    sp = t18("spnd_rh")
    it = [d for d in data.nuc("Rh-104m")["decay"] if d["mode"] == "IT"][0]
    return model.Rhodium(lam1=lam("Rh-104"), lam2=lam("Rh-104m"),
                         b_m=sp["isomer_feed"], b_it=float(it["br"]) / 100.0,
                         p_prompt=sp["prompt_fraction"])


def main() -> None:
    rep = Report()
    sp = t18("spnd_rh")
    rho = float(data.reg("materials18.density_Rh"))
    molar = float(data.nuclear()["atomic_weight"]["Rh"]["value"])
    n_rh = rho / molar * NA
    r = sp["emitter_diameter_cm"] / 2
    vol = math.pi * r * r * sp["emitter_length_cm"]
    sig = sigma0("Rh-103")
    rep.line("Rhodium emitter of the teaching SPND")
    rep.kv("Rh atoms per cm3", n_rh, ".4e")
    rep.kv("emitter volume", vol, ".5f", "cm3")
    rep.kv("sigma_0 Rh-103 (Atlas)", sig, ".1f", "b")
    rep.kv("Sigma = N sigma_0", n_rh * sig * 1e-24, ".3f", "1/cm")
    rep.kv("optical diameter Sigma d", n_rh * sig * 1e-24 * 2 * r, ".3f")
    cap = n_rh * vol * sig * 1e-24
    rep.kv("captures per unit flux N V sigma", cap, ".4f", "1/s per nv")
    s = model.spnd_sensitivity(n_rh, vol, sig, sp["beta_escape"])
    rep.kv("delayed sensitivity s_D", s, ".4e", "A per nv")
    rep.kv("current at phi = 1e14", s * sp["phi_incore"], ".4e", "A")
    rep.line()
    # emitter burnup
    rows = []
    for days in data.reg("ch18.c_group_cases")["chamber_days"]:
        left = math.exp(-sig * 1e-24 * sp["phi_incore"] * days * 86400.0)
        rows.append([days, left, 1 - left])
    rep.line("Emitter burnup at 1e14 nv (sensitivity falls with N)")
    rep.table(["days", "N/N0", "lost"], rows, [".0f", ".5f", ".5f"])
    rep.kv("loss per day (first day)", 1 - rows[0][1], ".5f")
    rep.line()
    rh = rhodium()
    rep.line("Step response i(t)/i_inf after a flux step 0 -> 1 at t = 0")
    rep.kv("lambda_1 Rh-104", rh.lam1, ".5f", "1/s")
    rep.kv("lambda_2 Rh-104m", rh.lam2, ".6f", "1/s")
    rep.kv("isomer feed b_m (teaching)", rh.b_m, ".3f")
    rep.kv("IT branch of Rh-104m", rh.b_it, ".4f")
    rep.kv("prompt share p_p (teaching)", rh.p_prompt, ".3f")
    rows = []
    no_iso = model.Rhodium(rh.lam1, rh.lam2, 0.0, rh.b_it, rh.p_prompt)
    for t in data.reg("ch18.c_group_cases")["spnd_times_s"]:
        rows.append([t, float(model.spnd_step(t, rh)), float(model.spnd_step(t, no_iso))])
    rep.table(["t s", "with Rh-104m", "Rh-104 only"], rows, [".1f", ".4f", ".4f"])
    rows = []
    for frac in (0.6321, 0.90, 0.99):
        rows.append([frac, model.time_to_fraction(model.spnd_step, frac, rh),
                     model.time_to_fraction(model.spnd_step, frac, no_iso)])
    rep.table(["fraction", "t with iso s", "t no iso s"], rows, [".4f", ".1f", ".1f"])
    tt = np.concatenate([np.linspace(0, 60, 61), np.linspace(62, 1200, 570)])
    csv("spnd", ["t", "rise", "rise_noiso", "drop"],
        [[float(t), float(model.spnd_step(t, rh)), float(model.spnd_step(t, no_iso)),
          float(model.spnd_drop(t, rh))] for t in tt])
    save(rep, "l_spnd")


if __name__ == "__main__":
    main()
