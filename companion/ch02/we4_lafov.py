"""WE 2-4 (E): a long-axial-FOV scanner -- trade lower activity against
shorter scans, and the effect on the campus's daily FDG demand. Also the
manager's own proposal: half the syringe with today's scanner.

Model (eq-ch02-iso-count): in the count-limited regime the image counts of a
whole-body study scale with s A t. The ratio s_long / s_today of a whole-body
scan is the one measured in 44 patients (Alberts et al. 2021), not the NEMA
ratio of a line source in air. The daily FDG activity uses the Chapter 1 batch
model unchanged (companion/ch01, loaded with homayoun.chapters.load).
"""
from __future__ import annotations

import math

import inputs
import model
from inputs import data, published, T_HALF_F18 as TH
from homayoun.chapters import load
from homayoun.decay import chain_factor
from homayoun.report import Report, write_csv

ch1 = load(1, "model")
in1 = load(1, "inputs")
STAFF_CAP = 28        # patients per day the Chapter 1 staff can serve


def patient_gain():
    """Vision minutes over Quadra minutes for the same lesion counts (and for
    the same signal to noise) in the same patients."""
    g = data.reg("pet_scanners.lafov_patient_gain")
    return g["vision_min"] / g["lesion_min"], g["vision_min"] / g["snr_min"]


def daily_fdg(n_fdg: int, dt: float, a_inj_GBq: float) -> float:
    """Total A_EOB (GBq) of two batches for n_fdg injections every dt min
    from pet.first_injection (the WE 1-2 plan, Chapter 1)."""
    t0 = in1.hhmm(data.reg("pet.first_injection"))
    times = ch1.schedule(t0, n_fdg, dt)
    eta_post = data.reg("fdg.qc_eff") * data.reg("fdg.syringe_eff")
    lead = data.reg("fdg.qc_min") + data.reg("fdg.onsite_transfer_min")
    f_pre = chain_factor(in1.stages_eob_to_release()[:2], TH)
    half = math.ceil(n_fdg / 2)
    tot = 0.0
    for g in (times[:half], times[half:]):
        if g:
            tot += ch1.batch_need(g, a_inj_GBq, g[0] - lead, TH, eta_post) / f_pre
    return tot


def demand_per_day():
    """Epidemiological need per working day and its FDG share (Ch 1)."""
    P = data.reg("campus.catchment_population")
    allx = sum(v for _, v in ch1.epi_scans(P, in1.indications()))
    fdg = sum(v for _, v in ch1.epi_scans(P, in1.fdg_indications()))
    return allx / data.reg("campus.work_days"), fdg / allx


def day(gain, a, t):
    """One policy over a working day: slot, places, served, FDG patients,
    daily activity at the end of bombardment, dose of one FDG patient."""
    n_sc = data.reg("pet.scanners")
    demand, share = demand_per_day()
    slot = data.reg("pet_protocol.overhead_min") + t
    cap = n_sc * model.capacity_per_scanner(
        data.reg("pet.day_hours"), data.reg("pet.availability"), slot)
    served = min(cap, STAFF_CAP, round(demand))
    n_fdg = round(served * share)
    eob = daily_fdg(n_fdg, slot / n_sc, a / 1000.0)
    fixed = daily_fdg(round(min(cap, 18) * share), slot / n_sc, a / 1000.0)
    return slot, cap, served, n_fdg, eob, fixed, \
        model.effective_dose(data.reg("dose_coeff.fdg_icrp128"), a)


# [start: solve]
def solve():
    a_ref = data.reg("fdg.admin_activity_MBq")
    t_ref = data.reg("pet_protocol.safov_acq_min")
    half = data.reg("pet_protocol.lafov_activity_factor") * a_ref
    g, _ = patient_gain()
    iso = model.iso_count_time
    cases = [("S0 today", 1.0, a_ref, t_ref),
             ("S1 long, same A", g, a_ref, iso(t_ref, 1.0, a_ref, g, a_ref)),
             ("S2 long, same t", g, a_ref / g, t_ref),
             ("S3 long, half A", g, half, iso(t_ref, 1.0, a_ref, g, half)),
             ("S4 long, half A, 2 x counts", g, half,
              2 * iso(t_ref, 1.0, a_ref, g, half)),
             ("M1 today, half A, same t", 1.0, half, t_ref),
             ("M2 today, half A, 40 min", 1.0, half, 40.0)]
    out = [(name, s, a, t, *day(s, a, t)) for name, s, a, t in cases]
    demand, share = demand_per_day()
    return demand, share, out
# [end: solve]


def half_dose_minutes():
    """Scan time that gives half the syringe the counts of today's 20 minutes:
    by the rule s A t, with decay during the scan, and with the NECR of the
    teaching scanner followed along the scan (fewer randoms)."""
    t_ref, lam = data.reg("pet_protocol.safov_acq_min"), math.log(2) / TH
    decay = -math.log(1 - 2 * (1 - math.exp(-lam * t_ref))) / lam
    sc = inputs.scanner_hs1()

    def counts(a_MBq, t):
        n, tot = 400, 0.0
        for i in range(n):
            u = (i + 0.5) * t / n
            c = model.operating_concentration(a_MBq, 60 + u, TH, 75)
            x, y, z, _, _ = model.count_rates(c, sc)
            tot += float(model.necr(x, y, z)) * 60 * t / n
        return tot
    full = counts(250, t_ref)
    lo, hi = 30.0, 60.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if counts(125, mid) < full else (lo, mid)
    return 2 * t_ref, decay, lo, full, counts(125, 2 * t_ref) / full


def main():
    demand, share, out = solve()
    g, g_snr = patient_gain()
    r = Report()
    r.kv("need per working day (Ch 1)", demand, ".2f", "patients")
    r.kv("FDG share of the need (Ch 1)", share, ".3f")
    r.kv("long over short scanner, patients", f"{g:.2f} (counts), "
         f"{g_snr:.1f} (signal to noise)")
    r.line()
    r.table(["case", "A MBq", "t min", "slot", "places/d", "served", "FDG/d"],
            [[o[0], o[2], o[3], o[4], o[5], o[6], o[7]] for o in out],
            ["s", ".1f", ".2f", ".1f", "d", "d", "d"])
    r.line("places/d = what the scanners allow; the Chapter 1 staff serve 28")
    r.line()
    r.table(["case", "A_EOB GBq", "/ S0", "A_EOB@18", "E mSv"],
            [[o[0], o[8], o[8] / out[0][8], o[9], o[10]] for o in out],
            ["s", ".1f", ".2f", ".1f", ".2f"])
    r.line("A_EOB = two batches, Chapter 1 chain; A_EOB@18 = same 18 patients")
    r.line()
    rule, decay, with_r, full, part = half_dose_minutes()
    r.line("Half the syringe on today's scanner: minutes for the same counts")
    r.kv("rule s A t", rule, ".1f", "min")
    r.kv("decay during the scan included", decay, ".1f", "min")
    r.kv("decay and fewer randoms (HS-1 NECR curve)", with_r, ".1f", "min")
    r.kv("noise-equivalent counts of today's scan", full / 1e6, ".1f", "million")
    cubes = 1e6 * data.reg("pet_protocol.body_volume_L") / 4 ** 3
    seen = (published("vision")["afov_cm"]
            / data.reg("teach02.journey")["length_cm"])
    r.kv("these counts per 4-mm cube, whole body", full / cubes, ".0f")
    r.kv("the same with the bed fixed (26 of 170 cm)",
         full / cubes / seen, ".0f")
    r.kv("half syringe, 40 min: share of these counts", part, ".3f")
    r.line()
    t_snr = model.iso_count_time(20.0, 1.0, 250.0, g_snr, 125.0)
    r.kv("S3 with the signal-to-noise gain: t / places",
         f"{t_snr:.1f} min / {day(g_snr, 125.0, t_snr)[1]}")
    r.save("companion/ch02/expected/we4_lafov.txt")

    rows = [[k, 20 * 250 / k, 20 * 250 / (g * k)] for k in range(10, 321, 2)]
    write_csv("diagrams/data/ch02-lafov.csv", ["A", "tsa", "tlong"], rows)
    write_csv("diagrams/data/ch02-lafov-pts.csv", ["A", "t"],
              [[o[2], o[3]] for o in out])


if __name__ == "__main__":
    main()
