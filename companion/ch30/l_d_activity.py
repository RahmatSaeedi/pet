"""Lesson sec-ch30-d-activity: from peak area to activity, with the decay
during the count and the Lu-177 / Lu-177m shared line.

    python companion/ch30/l_d_activity.py
"""
import math

import numpy as np

import calib as k
import common as c
import lib_d as d
import model as m
from common import Report


def main() -> None:
    rep = Report()
    rep.line("Decay during the count: F = lam T / (1 - exp(-lam T))")
    rows = []
    for nuc, tc in [("F-18", 1800.0), ("F-18", 600.0), ("Ga-68", 1800.0),
                    ("Tc-99m", 1800.0), ("Lu-177", 1800.0),
                    ("Mo-99", 1800.0)]:
        lam = c.lam_s(nuc)
        rows.append([nuc, m.LN2 / lam / 60.0, tc, lam * tc,
                     m.decay_during_count(lam, tc),
                     1 + lam * tc / 2 + (lam * tc) ** 2 / 12])
    rep.table(["nuclide", "T1/2 min", "T s", "lam T", "F exact", "F series"],
              rows, ["s", ".2f", ".0f", ".5f", ".5f", ".5f"])
    rep.line()
    lam = c.lam_s("F-18")
    rep.line("F-18: decay to the reference time, delay 45 min")
    rep.kv("exp(lam dt), dt = 2700 s", math.exp(lam * 2700.0), ".4f")
    rep.line()
    # Lu-177 vial with the isomer
    lu = c.qc()["lu177_pair"]
    i177_208 = 0.1041
    im_208, im_378 = 0.554, 0.294
    a177, ratio = 5.0e5, 8.1e-4
    am = a177 * ratio
    t_live, t_real = 1800.0, 1800.0
    f_dec = m.decay_during_count(c.lam_s("Lu-177"), t_real)
    fit = k.fit_efficiency(k.calibration_record(), 4)
    e208, u208 = k.eps_fit(fit, 208.3662)
    e378, u378 = k.eps_fit(fit, 378.5036)
    et208, et378 = k.eps_true(208.3662), k.eps_true(378.5036)
    rng = np.random.default_rng(3014)
    nch = 5

    def one(e, eps, sig_rate):
        fw = k.fwhm_hpge(e)
        b = (k.background_rate(e) + 0.004) * t_live      # per channel
        mean_peak = sig_rate * eps * t_live
        g = rng.poisson(mean_peak + nch * b)
        b1 = rng.poisson(5 * b)
        b2 = rng.poisson(5 * b)
        net, u = m.roi_net(float(g), float(b1), float(b2), nch, 5)
        return net, u, b, fw

    n378, un378, b378, _ = one(378.5036, et378, am * im_378)
    n208, un208, b208, _ = one(208.3662, et208, a177 * i177_208 + am * im_208)
    rep.line("Synthetic record, Lu-177 vial 5.0e5 Bq, Lu-177m/Lu-177 = 8.1e-4")
    rep.kv("true A(Lu-177m) = ratio x A", am, ".1f", "Bq")
    rep.kv("N net 378.50 keV", n378, ".0f")
    rep.kv("u(N) 378.50", un378, ".1f")
    rep.kv("N net 208.37 keV", n208, ".0f")
    rep.kv("u(N) 208.37", un208, ".1f")
    rep.line()
    a_m = n378 / (e378 * im_378 * t_live) * m.decay_during_count(
        math.log(2) / (lu["lu177m"]["half_life_d"] * 86400), t_real)
    r208 = n208 / (e208 * t_live)
    a_naive = r208 / i177_208 * f_dec
    a_corr = (r208 - a_m * im_208) / i177_208 * f_dec
    rep.kv("A(Lu-177m) from 378.5 keV", a_m, ".1f", "Bq")
    rep.kv("share of 208 keV rate from isomer", a_m * im_208 / r208 * 100, ".3f", "%")
    rep.kv("A(Lu-177) uncorrected", a_naive, ".0f", "Bq")
    rep.kv("A(Lu-177) corrected", a_corr, ".0f", "Bq")
    rep.kv("true A(Lu-177)", a177, ".0f", "Bq")
    rep.kv("uncorrected bias vs true", (a_naive / a177 - 1) * 100, ".3f", "%")
    rep.kv("corrected deviation vs true", (a_corr / a177 - 1) * 100, ".3f", "%")
    u_cnt = math.sqrt((un208 / n208) ** 2) * a_corr
    rep.kv("u from counting, 208 keV", u_cnt / a_corr * 100, ".3f", "%")
    u_iso = a_m * im_208 / i177_208 * f_dec * un378 / n378
    rep.kv("u of the isomer term", u_iso / a_corr * 100, ".4f", "%")
    rep.kv("u of eps(208) from the fit", u208 * 100, ".3f", "%")
    rep.kv("eps_fit / eps_true at 208", e208 / et208, ".4f")
    rep.save("companion/ch30/expected/l_d_activity.txt")


if __name__ == "__main__":
    main()
