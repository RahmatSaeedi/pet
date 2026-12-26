"""Chapter 2 lesson (sec-ch02-j-dose): two bounds on the mean whole-body
absorbed dose of an FDG study with physical decay only (no excretion), to
check the order of magnitude of E = c_E A (A-033, A-022, A-008).

Lower bound: only the positron kinetic energy is absorbed (mean energy x
beta+ fraction). Upper bound: also all of the 2 x 511 keV of every
annihilation. The real absorbed energy lies between (part of the photon
energy escapes; excretion removes activity, the bladder concentrates it).
"""
from __future__ import annotations

import inputs
import model
from inputs import data
from homayoun.report import Report


# [start: solve]
def solve():
    a0 = 1e6 * data.reg("fdg.admin_activity_MBq")               # Bq
    th = data.half_life("F-18", "s")
    m = data.reg("pet_protocol.body_mass_kg")
    b = inputs.beta_plus("F-18")
    e_pos = b * data.nuc("F-18")["beta_plus"]["mean_keV"] / 1000.0   # MeV
    e_gam = b * 2.0 * data.constant("me_c2_MeV")                       # MeV
    n = model.cumulated_decays(a0, th)
    lo = model.mean_absorbed_dose_mGy(n, e_pos, m)
    hi = model.mean_absorbed_dose_mGy(n, e_pos + e_gam, m)
    e = model.effective_dose(data.reg("dose_coeff.fdg_icrp128"), a0 / 1e6)
    bladder = data.reg("dose_coeff.fdg_bladder_wall_icrp128") * a0 / 1e6
    w_bl = data.reg("dose_coeff.icrp60_wT_bladder")
    return dict(a0=a0, th=th, n=n, e_pos=e_pos, e_gam=e_gam, lo=lo, hi=hi,
                e=e, m=m, bladder=bladder, w_bl=w_bl)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("injected activity", s["a0"] / 1e6, ".0f", "MBq")
    r.kv("mean life 1/lambda", s["th"] / 0.6931471805599453, ".0f", "s")
    r.kv("cumulated decays A0/lambda", s["n"], ".4e")
    r.kv("positron energy per decay", s["e_pos"], ".4f", "MeV")
    r.kv("photon energy per decay", s["e_gam"], ".4f", "MeV")
    r.kv("body mass", s["m"], ".0f", "kg")
    r.kv("mean dose, positrons only", s["lo"], ".2f", "mGy")
    r.kv("mean dose, all energy absorbed", s["hi"], ".2f", "mGy")
    r.kv("effective dose c_E A (ICRP 128)", s["e"], ".2f", "mSv")
    r.line()
    r.kv("bladder wall dose (ICRP 128)", s["bladder"], ".1f", "mGy")
    r.kv("w_T x H, bladder (ICRP 60 w_T)", s["w_bl"] * s["bladder"], ".2f",
         "mSv")
    r.kv("share of E from the bladder", s["w_bl"] * s["bladder"] / s["e"],
         ".2f")
    r.save("companion/ch02/expected/dosebound.txt")


if __name__ == "__main__":
    main()
