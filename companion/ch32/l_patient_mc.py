"""Lesson l: photons that scatter in the patient's body are not lost. A Monte
Carlo of a uniform water cylinder (511 keV, Compton and photoelectric from
Chapter 33's cross sections) counts them. Output cached in
expected/patient_mc.json; run with --refresh to repeat."""
import json
import math
import os
import sys

import numpy as np

import common as c

m33 = c.load(33, "model")
OUT = os.path.join(c.ROOT, "companion", "ch32", "expected", "patient_mc.json")
MEC2 = 0.51099895


# [start: walk]
def escape(R, H, n, rng, cos_w, ring, half):
    """Follow n photons born uniformly in a water cylinder. Two answers, each
    relative to the same activity as a bare point (response: air kerma):
    far away and square to the axis, and on a ring at distance `ring`."""
    w = m33.make_medium("water")
    k0 = float(m33.air_kerma_response(MEC2))
    rho, a = R * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
    x = np.stack([rho * np.cos(a), rho * np.sin(a), H * (rng.random(n) - 0.5)], axis=1)
    d, E, hits = m33._iso(n, rng), np.full(n, MEC2), np.zeros(n, int)
    far, near = [0.0, 0.0], [0.0, 0.0]                 # [uncollided, scattered]
    while E.size:
        A = np.maximum(d[:, 0] ** 2 + d[:, 1] ** 2, 1e-30)
        B = x[:, 0] * d[:, 0] + x[:, 1] * d[:, 1]
        side = (-B + np.sqrt(np.maximum(B * B + A * (R * R - x[:, 0] ** 2 - x[:, 1] ** 2), 0))) / A
        end = (H / 2 - x[:, 2] * np.sign(d[:, 2])) / np.maximum(np.abs(d[:, 2]), 1e-30)
        s = -np.log(rng.random(E.size)) / w.mu(E)
        gone = s > np.minimum(side, end)
        k = m33.air_kerma_response(E) / k0
        for j, sel in enumerate((gone & (hits == 0), gone & (hits > 0))):
            far[j] += float(k[sel & (np.abs(d[:, 2]) < cos_w)].sum()) / (n * cos_w)
            t = (-B + np.sqrt(np.maximum(B * B + A * (ring ** 2 - x[:, 0] ** 2 - x[:, 1] ** 2), 0))) / A
            z = x[:, 2] + t * d[:, 2]
            on = sel & (np.abs(z) < half)
            px = (x[:, 0] + t * d[:, 0]) / ring
            py = (x[:, 1] + t * d[:, 1]) / ring
            cosn = np.maximum(px * d[:, 0] + py * d[:, 1], 0.05)
            near[j] += float((k[on] / cosn[on]).sum()) / (2 * math.pi * ring * 2 * half) \
                * 4 * math.pi * ring ** 2 / n
        x, d, E, hits, s = x[~gone], d[~gone], E[~gone], hits[~gone], s[~gone]
        x = x + d * s[:, None]
        comp = rng.random(E.size) < w.mu(E, "incoh") / w.mu(E)
        x, d, E, hits = x[comp], d[comp], E[comp], hits[comp] + 1
        cs = m33.kn_sample_cos(E, rng)
        d = m33._rotate(d, cs, rng)
        E = E / (1 + E / MEC2 * (1 - cs))
        live = E > 0.02
        x, d, E, hits = x[live], d[live], E[live], hits[live]
    return far + near
# [end: walk]


def run(R, n, seed, ring=None):
    q = c.reg("patient_mc")
    rng = np.random.default_rng(seed)
    nb = 20
    b = np.array([escape(R, q["length_cm"], n // nb, rng, q["cos_window"], ring or q["ring_radius_cm"],
                         q["ring_half_height_cm"]) for _ in range(nb)])
    tot = np.stack([b[:, 0] + b[:, 1], b[:, 2] + b[:, 3]], axis=1)
    return {"R": R, "n": n, "far_unc": b[:, 0].mean(), "far_all": tot[:, 0].mean(),
            "near_unc": b[:, 2].mean(), "near_all": tot[:, 1].mean(),
            "se_far": tot[:, 0].std(ddof=1) / math.sqrt(nb), "se_near": tot[:, 1].std(ddof=1) / math.sqrt(nb)}


def result(refresh=False):
    if refresh or not os.path.exists(OUT):
        q = c.reg("patient_mc")
        R0 = float(c.reg("patient")["torso_radius_cm"])
        res = {f"{R:g}": run(R, int(q["n_hist"]), int(q["seed"])) for R in (9.0, R0, 15.0)}
        # the published measurement: 1 m from the CHEST, so R0 + 100 cm from the axis
        res["chest_1m"] = dict(run(R0, int(q["n_hist"]), int(q["seed"]) + 1, R0 + 100.0), ring=R0 + 100.0)
        with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(res, fh, indent=1)
    with open(OUT, encoding="utf-8") as fh:
        return json.load(fh)


if __name__ == "__main__":
    res = result("--refresh" in sys.argv)
    r = c.Report()
    r.line("water cylinder, uniform F-18, air kerma relative to a bare point")
    r.table(["R cm", "far, uncoll.", "far, all", "se", "1 m, uncoll.", "1 m, all", "se"],
            [[v["R"], v["far_unc"], v["far_all"], v["se_far"], v["near_unc"], v["near_all"], v["se_near"]]
             for k, v in res.items() if k != "chest_1m"], [".0f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line("far: square to the axis, body small against the distance;")
    r.line("1 m: ring at 1 m from the axis, 20 cm high, at mid height")
    v = res["chest_1m"]
    r.kv("detector 1 m from the chest: distance from the axis", v["ring"], ".0f", "cm")
    r.kv("  all photons, relative to a bare point there", v["near_all"], ".4f")
    r.kv("  standard error", v["se_near"], ".4f")
    r.kv("  relative to a bare point at 1 m", v["near_all"] * (100.0 / v["ring"]) ** 2, ".4f")
    r.save(c.out("l_patient_mc"))
