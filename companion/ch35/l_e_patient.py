"""Lesson sec-ch35-e-patient: the activity-time trade-off of a PET study.
Counts ~ injected activity times the decay-weighted scan time; patient dose
~ coefficient times activity. Output: expected/l_e_patient.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def weighted_window(tau_min, t0_min, scan_min):
    """Integral of exp(-t/tau) over the scan, in minutes of fresh activity."""
    start = tau_min * math.exp(-t0_min / tau_min)
    return start * (1.0 - math.exp(-scan_min / tau_min))


def scan_time_for(a_mbq, counts_ref, tau_min, t0_min):
    """Scan time (min) that gives the reference counts at activity a_mbq."""
    need = counts_ref / a_mbq
    x = need / (tau_min * math.exp(-t0_min / tau_min))
    return -tau_min * math.log(1.0 - x) if x < 1.0 else float("inf")
# [end: solve]


def main():
    pp = data.reg("ch35.patient_protocol")
    tau = m.tau_h(c.f18()["t_half_h"]) * 60.0
    e = data.reg("dose_coeff.fdg_icrp128")
    a_ref = data.reg("fdg.admin_activity_MBq")
    ref = a_ref * weighted_window(tau, pp["uptake_min"], pp["acquisition_min"])
    r = Report()
    r.kv("tau (min)", tau, ".2f")
    r.kv("reference activity (MBq)", a_ref, ".0f")
    r.kv("reference weighted window (min)",
         weighted_window(tau, pp["uptake_min"], pp["acquisition_min"]), ".3f")
    r.line()
    rows, base_thr = [], None
    for a in pp["activities_MBq"]:
        t = scan_time_for(a, ref, tau, pp["uptake_min"])
        slot = t + pp["overhead_min"]
        per_day = pp["day_min"] * pp["availability"] / slot
        base_thr = base_thr or per_day
        rows.append([a, e * a, t, slot, per_day])
    r.table(["A (MBq)", "E (mSv)", "scan (min)", "slot (min)", "per day"], rows,
            [".1f", ".2f", ".1f", ".1f", ".2f"])
    r.line()
    row = {x[0]: x for x in rows}
    r.kv("half activity: dose against reference (base: reference)",
         row[125.0][1] / row[250.0][1] - 1.0, ".3f")
    r.kv("half activity: scan time against reference (base: reference)",
         row[125.0][2] / row[250.0][2] - 1.0, ".3f")
    r.kv("half activity: patients per day against reference (base: reference)",
         row[125.0][4] / row[250.0][4] - 1.0, ".3f")
    r.kv("dose per patient-day ratio, half / reference",
         row[125.0][1] * row[125.0][4] / (row[250.0][1] * row[250.0][4]), ".3f")
    r.line()
    r.line("same activity, later start (uptake 90 min)")
    t90 = scan_time_for(a_ref, ref, tau, 90.0)
    r.kv("scan time for equal counts (min)", t90, ".1f")
    r.save("companion/ch35/expected/l_e_patient.txt")


if __name__ == "__main__":
    main()
