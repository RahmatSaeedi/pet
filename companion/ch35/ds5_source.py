"""Design studio DS-V, tasks 1 and 2: the patient as a source, and what the
office wall does to its photons (Chapters 32, 33, 34 and near_body, by name).
Output: expected/ds5_source.txt"""
from __future__ import annotations

import math

import common as c35
import near_body as nb
from ds5_lib import Report, load, val

c34 = load(34, "common")
suite = load(34, "l_suite")
A0 = c34.A_FDG                     # MBq per patient
VISITS = suite.visits(2)           # visits a year in one uptake room


# [start: source]
def source() -> dict:
    """One patient, then one year of one uptake room, at 1 m from the body axis."""
    g = c35.gamma_f18()
    rt, tau = val(34, "decay.Rt_uptake"), val(34, "decay.tau_F18")
    fb, f1, f05 = c34.FB, nb.factor(1.0), nb.factor(0.5)
    ek = c35.effective_per_kerma("AP")
    point = g * A0
    visit = point * fb * rt * 1.0          # one hour, 1 Gy taken as 1 Sv (Ch 34)
    return dict(g=g, a0=A0, rt=rt, tau=tau, fb=fb, f1=f1, f05=f05, ek=ek,
                rate_point=point, rate_fb=point * fb, rate_1m=point * f1,
                rate_05=point / 0.25 * f05, visit=visit,
                visit_own=point * f1 * rt * ek, visits=VISITS,
                d1=visit * VISITS / 1000.0,
                fall=(1 / 0.25 * f05) / f1)
# [end: source]


# [start: wall]
def wall(s: dict) -> dict:
    """Transmission needed in the office, the narrow-beam answer, and the share
    of scattered photons in what really arrives there."""
    d = c34.GEO["d_wall_m"]
    bare = s["d1"] / d ** 2
    b = c34.P_B / bare
    out = dict(d=d, bare=bare, B=b)
    for mat, key, x_ref in (("Pb", "Pb", 2.0), ("concrete", "con", 15.0)):
        mu = val(34, f"atten.mu_{mat}_511keV_total")
        x = math.log(1 / b) / mu
        out[key] = dict(mu=mu, narrow=x, broad=c34.mc_x(b, mat), over=c34.b_of(x, mat) / b,
                        x_ref=x_ref, b_ref=c34.b_of(x_ref, mat), n_ref=math.exp(-mu * x_ref))
        q = out[key]
        q["build"] = q["b_ref"] / q["n_ref"]
        q["scattered"] = 1 - 1 / q["build"]
        q["build_x"] = c34.b_of(x, mat) / math.exp(-mu * x)
    out["mu_nocoh"] = val(33, "attenuation.lead.0p511MeV.mu_per_cm_no_coherent")
    out["narrow_nocoh"] = math.log(1 / b) / out["mu_nocoh"]
    # share of photons that lost energy in the lead: coherent scattering not counted
    out["lost"] = {x: 1 - math.exp(-out["mu_nocoh"] * x) / c34.b_of(x) for x in (out["Pb"]["narrow"], 2.0)}
    return out
# [end: wall]


def others() -> dict:
    """The other sources of the campus in Chapters 32-34, each without a wall."""
    return dict(hotcell=1000 * val(32, "hotcell.peak_kerma_yardstick.teaching_week"),
                vault=val(34, "vault.neutron_rate_no_wall"),
                waste=val(34, "waste_store.annual_no_wall"),
                scan=val(34, "scan_room.D1_annual_at_1m"))


def main():
    s = source()
    w, o = wall(s), others()
    r = Report()
    r.line("DS-V task 1: the patient as a source (250 MBq, at injection)")
    r.kv("Gamma F-18 (uGy m2/(MBq h))", s["g"], ".4f")
    r.kv("bare point, 1 m (uGy/h)", s["rate_point"], ".2f")
    r.kv("patient, 1 m, factor 0.64 (uGy/h)", s["rate_fb"], ".2f")
    r.kv("patient, 1 m, factor 0.621 (uGy/h)", s["rate_1m"], ".2f")
    r.kv("patient, 0.5 m, factor 0.445 (uGy/h)", s["rate_05"], ".2f")
    r.kv("0.5 m over 1 m", s["fall"], ".3f")
    r.kv("one visit, one hour, 1 m (uSv), Chapter 34", s["visit"], ".2f")
    r.kv("  the same, 0.621 x 1.03 (uSv)", s["visit_own"], ".2f")
    r.kv("0.64 x 1 and 0.621 x 1.03", s["f1"] * s["ek"], ".4f")
    r.kv("visits a year in the room", s["visits"], ".0f")
    r.kv("a year at 1 m, no wall (mSv)", s["d1"], ".2f")
    r.line("other sources, no wall")
    r.kv("hot cell, 1 m, teaching week (mGy/h)", o["hotcell"], ".2f")
    r.kv("cyclotron, two targets, 2.3 m (mSv/h)", o["vault"], ".0f")
    r.kv("waste store, 1.5 m (mSv/a)", o["waste"], ".1f")
    r.kv("scan room, 1 m (mSv/a)", o["scan"], ".2f")
    r.line()
    r.line("DS-V task 2: the office wall")
    r.kv("office, no wall, 2.5 m (mSv/a)", w["bare"], ".3f")
    r.kv("transmission needed", w["B"], ".4f")
    for key, unit, f in (("Pb", "mm", 10), ("con", "cm", 1)):
        q = w[key]
        r.kv(f"{key}: narrow beam ({unit})", q["narrow"] * f, ".2f")
        r.kv(f"{key}: broad beam ({unit})", q["broad"] * f, ".2f")
        r.kv(f"{key}: dose over goal behind the narrow-beam wall", q["over"], ".2f")
        r.kv(f"{key}: at {q['x_ref'] * f:.0f} {unit}: broad", q["b_ref"], ".4f")
        r.kv(f"{key}:   narrow", q["n_ref"], ".4f")
        r.kv(f"{key}:   buildup factor", q["build"], ".2f")
        r.kv(f"{key}:   scattered share of the kerma", q["scattered"], ".3f")
    for x, y in w["lost"].items():
        r.kv(f"Pb: scattered share without coherent, {x * 10:.1f} mm", y, ".3f")
    r.kv("Pb: narrow without coherent (mm)", w["narrow_nocoh"] * 10, ".2f")
    r.save("companion/ch35/expected/ds5_source.txt")


if __name__ == "__main__":
    main()
