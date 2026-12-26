"""Lesson programs: the source term of an uptake-room patient (F-18).
Output: expected/l_source.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: gamma]
def gamma_chain():
    """Air-kerma rate constant of F-18 from data: n * E * (mu_en/rho)_air / 4 pi."""
    n = m.n_photons_511()
    muen = m.muen_rho("air", m.E511)
    return n, muen, m.gamma_air_kerma()
# [end: gamma]


def body_by_distance(refresh=False):
    """Chapter 32's cylinder patient, detector ring at 1, 2.5 and 4 m from the axis:
    (all photons) over (bare point at the same distance)."""
    import json
    import os
    out = os.path.join(c.ROOT, "companion", "ch34", "expected", "body_distance.json")
    if refresh or not os.path.exists(out):
        from homayoun.chapters import load
        p = load(32, "l_patient_mc")
        res = {}
        for ring in (100.0, 250.0, 400.0):
            r = p.run(12.0, 4000000, 34, ring)
            res[f"{ring:g}"] = {"all": float(r["near_all"]), "se": float(r["se_near"]), "n": 4000000}
        with open(out, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(res, fh, indent=1)
    with open(out, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    rep = Report()
    n, muen, g = gamma_chain()
    up = c.UP
    rep.line("F-18 source term of an uptake-room patient")
    rep.kv("511 keV photons per decay", n, ".4f")
    rep.kv("(mu_en/rho) air at 511 keV, cm2/g", muen, ".5f")
    rep.kv("Gamma re-derived here (uGy m2 / MBq h)", g, ".4f")
    rep.kv("Gamma, Chapter 32 gammaK.F-18 (owner, used)", c.GAMMA, ".4f")
    rep.kv("re-run: here / Chapter 32 - 1", g / c.GAMMA - 1, ".1e")
    rep.kv("half-life F-18 (min)", data.half_life("F-18", "min"), ".2f")
    lam = m.lam_per_min()
    rep.kv("lambda (1/min)", lam, ".6f")
    rep.kv("mean life tau (h)", m.tau_h(), ".4f")
    a0 = c.A_FDG
    rep.kv("A0 (MBq)", a0, ".0f")
    rep.kv("rate at 1 m, no body (uGy/h)", g * a0, ".2f")
    rep.kv("body factor f_b", c.FB, ".2f")
    rep.kv("rate at 1 m with body (uSv/h)", g * a0 * c.FB, ".2f")
    t_up = up["uptake_min"]
    rt = m.time_avg_factor(t_up)
    rep.kv("decay factor at end of uptake", m.decay_factor(t_up), ".4f")
    rep.kv("R_t over 60 min", rt, ".4f")
    d1 = g * a0 * c.FB * rt * t_up / 60.0
    rep.kv("uptake dose per visit at 1 m (uSv)", d1, ".3f")
    t0 = t_up + up["setup_min"]
    t1 = t0 + up["scan_min"]
    scan_int = (math.exp(-m.lam_per_min() * t0) - math.exp(-m.lam_per_min() * t1)) \
        / m.lam_per_min() / 60.0
    d1s = g * a0 * c.FB * scan_int
    rep.kv("scan window start / end (min)", f"{t0:.0f} / {t1:.0f}")
    rep.kv("scan dose per visit at 1 m (uSv)", d1s, ".3f")
    rep.kv("scan / uptake dose ratio", d1s / d1, ".4f")
    rep.line()
    rep.line("integral over all time, A0 * tau, vs the 60 min window")
    full = g * a0 * c.FB * m.tau_h()
    rep.kv("A0*tau dose at 1 m (uSv)", full, ".3f")
    rep.kv("uptake share of the whole", d1 / full, ".4f")
    rep.line()
    rep.line("body factor, Chapter 32 Monte Carlo, against the distance from the axis")
    for k, v in body_by_distance().items():
        rep.line(f"  {float(k) / 100:.1f} m: {v['all']:.4f} +- {v['se']:.4f}  (n = {v['n']})  over f_b: {v['all'] / c.FB:.3f}")
    a = data.nuclear()["photon_dose_511keV"]
    phi_k = 0.511 * m.muen_rho("air", 0.511) * 1.602176634e-10 * 1e12      # pGy cm2
    rep.kv("air kerma per fluence, 511 keV (pGy cm2)", phi_k, ".3f")
    rep.kv("effective dose / air kerma, from the front (Sv/Gy)", a["AP"] / phi_k, ".3f")
    rep.kv("effective dose / air kerma, turning (Sv/Gy)", a["ROT"] / phi_k, ".3f")
    k1 = c.key(32, "patient.self_shield_factor.mc_at_1m") * g
    rep.kv("patient constant, Ch 32 MC at 1 m (uGy m2/(MBq h))", k1, ".4f")
    rep.kv("  as effective dose from the front (uSv m2/(MBq h))", k1 * a["AP"] / phi_k, ".4f")
    rep.kv("patient constant used here, Gamma f_b", g * c.FB, ".4f")
    rep.save("companion/ch34/expected/l_source.txt")


if __name__ == "__main__":
    main()
