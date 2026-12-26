"""Lesson sec-ch30-h-model: the two measurement models and the numbers of
their input quantities (type A or B, random or systematic).

    python companion/ch30/l_h_model.py
"""
import math

import calib as k
import common as c
from common import Report

SAVE = "companion/ch30/expected/l_h_model.txt"


def main() -> None:
    rep = Report()
    rep.line("Dose-calibrator model: A = R_net C_ref C_set C_geo C_lin e^(lam dt)")
    rows = k.dc_budget("F-18")
    tab = [[x["key"], x["type"], x["cls"], x["cu"] * 100] for x in rows]
    rep.table(["input", "type", "class", "c*u (rel) %"], [t[:3] + [t[3]] for t in tab],
              ["s", "s", "s", ".4f"])
    rep.line()
    a = c.t30("assay_inputs")
    rep.kv("u(repeat) = 0.30 % / sqrt(5)", a["repeat_rel"] / math.sqrt(a["readings"]) * 100, ".4f", "%")
    rep.kv("u(dt) = 15 s -> lam u(dt), F-18", c.lam_s("F-18") * a["timing_s"] * 100, ".4f", "%")
    rep.kv("u(dt) = 15 s -> lam u(dt), Lu-177", c.lam_s("Lu-177") * a["timing_s"] * 100, ".5f", "%")
    rep.line()
    rep.line("HPGe model: A = N/(eps I t) C_sum C_dec e^(lam dt)")
    h = c.t30("hpge_assay_inputs")
    rep.kv("live time", h["live_time_s"], ".0f", "s")
    rep.kv("geometry", h["geometry_rel"] * 100, ".2f", "%")
    rep.kv("summing", h["summing_rel"] * 100, ".2f", "%")
    rep.kv("dead time", h["dead_rel"] * 100, ".2f", "%")
    rep.kv("u(I)/I, Lu-177 208.37 keV", 0.04 / 10.41 * 100, ".3f", "%")
    rep.kv("u(dt) = 20 s -> lam u(dt), Lu-177", c.lam_s("Lu-177") * h["timing_s"] * 100, ".5f", "%")
    rep.line()
    rep.line("Chain: reference -> setting -> sample (relative, independent)")
    ref, st = a["ref_source_rel"], a["setting_rel"]
    rep.kv("u(reference source)", ref * 100, ".2f", "%")
    rep.kv("u(setting transfer)", st * 100, ".2f", "%")
    rep.kv("sample inherits sqrt(ref^2+set^2)", math.hypot(ref, st) * 100, ".3f", "%")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
