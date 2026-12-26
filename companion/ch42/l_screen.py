"""Lesson g-screen: screening of industrial hazards by frequency, and combining external hazards.

Run after l_aircraft, l_explosion, l_met, l_curve (it reads their published numbers)."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report
S = c.SCR


def main():
    r = Report()
    pub = c.pub_load()
    sec = S["sector_deg"]
    r.line(f"neighbouring depot at {S['depot_dist_km']} km, release {S['depot_release_per_a']:.0e} per year")
    r.line(f"the cloud must travel toward the site: fraction of hours with the wind in a {sec} deg sector")
    f_dir = pub["met_sector_frac"]
    r.line(f"  record, sector toward the site: {f_dir:.4f}")
    rng = np.random.default_rng(1)
    # wind-direction fraction for the opposite side from the same mixture (analytic)
    kap = c.MET["prev_kappa"]
    from scipy.special import i0
    def frac(center_from):
        th = np.radians(np.linspace(center_from - sec / 2, center_from + sec / 2, 2001))
        vm = np.exp(kap * np.cos(th - math.radians(c.MET["prev_dir_deg"]))) / (2 * math.pi * i0(kap))
        return c.MET["prev_w"] * float(np.trapezoid(vm, th)) + (1 - c.MET["prev_w"]) * sec / 360.0
    f_analytic = frac(270.0)
    f_opposite = frac(90.0)
    r.line(f"  analytic mixture, wind from 270 deg: {f_analytic:.4f} (record {f_dir:.4f}); from 90 deg: {f_opposite:.4f}")
    r.line(f"  ratio between the two sides of the depot: {f_analytic / f_opposite:.2f}")
    r.line()
    rows = []
    cut = S["cutoff_per_a"]
    # (name, release freq, conditional probability chain, resulting frequency)
    items = [
        ("depot release, wind toward site", S["depot_release_per_a"], f_analytic * S["cond_prob"]),
        ("depot release, site upwind side", S["depot_release_per_a"], f_opposite * S["cond_prob"]),
        ("road tanker explosion, > 5 kPa", pub["ex_freq"], 1.0),
        ("aircraft impact (lesson g-aircraft)", pub["ac_total"], 1.0),
    ]
    for nm, f0, pc in items:
        rows.append([nm, f0, pc, f0 * pc, f0 * pc / cut])
    r.table(["event", "init. [1/a]", "cond.", "freq [1/a]", "/cutoff"], rows, ["s", ".2e", ".4f", ".3e", ".1f"])
    r.line(f"cutoff {cut:.0e} per year is an ILLUSTRATION of screening, not a published criterion")
    r.line()
    life = c.LIFE["life_y"]
    ps = [(1 / c.LIFE["tr_c"], "seismic level of the 1e4-a return period"),
          (1 / c.LIFE["tr_c"], "flood level of the 1e4-a return period"),
          (1 / c.LIFE["tr_c"], "wind speed of the 1e4-a return period"),
          (pub["ac_total"], "aircraft impact"), (items[0][1] * items[0][2], "depot cloud toward the site")]
    r.line(f"probability over a life of {life:.0f} a of at least one occurrence of each")
    rows = []
    pl = []
    for fr, nm in ps:
        p = m.p_exceed(fr, life)
        pl.append(p)
        rows.append([nm, fr, p])
    r.table(["hazard", "annual rate", "P over life"], rows, ["s", ".3e", ".4e"])
    ind = 1 - float(np.prod([1 - p for p in pl]))
    up = min(1.0, sum(pl))
    lo = max(pl)
    r.line(f"any of the five: independent {ind:.4e}; sum bound {up:.4e}; largest single {lo:.4e}")
    r.line("independence gives a value just under the sum; full dependence (one cause) gives the largest single")
    r.line("a common cause (an earthquake that causes a flood) makes the truth lie between the two bounds")
    c.publish(scr_f_toward=f_analytic, scr_f_opp=f_opposite, scr_rows=[[float(v) for v in row[1:]] for row in rows],
              scr_ind=ind, scr_sum=up, scr_max=lo, scr_ratio_sides=f_analytic / f_opposite)
    r.save(c.out("l_screen"))


if __name__ == "__main__":
    main()
