"""Shared by l_f_workflow.py, we2_workflow.py and handover.py: dose per
patient to one technologist, task by task (photon air kerma, uGy)."""
import json
import os

import common as c
from common import m, data
import near_body as nb
from homayoun.report import ROOT


# [start: solve]
def per_task(a_inj_mbq=250.0, shield_T=1.0, dist_scale=1.0, drop=()):
    """List of (id, activity MBq, rate uGy/h, uGy per patient)."""
    w = data.reg("ch35.workflow")
    g, th = c.gamma_f18(), c.f18()["t_half_h"]
    out = []
    for t in w["tasks"]:
        if t["id"] in drop:
            out.append((t["id"], 0.0, 0.0, 0.0))
            continue
        a = a_inj_mbq * m.decay_factor(th, t["delay_min"] / 60.0)
        d = t["distance_m"] * (dist_scale if t["source"] == "patient" else 1.0)
        # the body factor belongs to a distance: a patient is not a point
        f = nb.factor(d) if t["source"] == "patient" else shield_T
        rate = m.point_rate(g, a, d) * f
        out.append((t["id"], a, rate, rate * t["seconds"] / 3600.0))
    return out
# [end: solve]


def measured_over_model():
    """Measured rate beside 152 patients over the model of Chapter 32, for the
    bedside chain of this chapter: Chapter 32 lets 15 % of the activity leave
    with the urine, `per_task` does not, so its loss is taken out here."""
    with open(os.path.join(ROOT, "companion", "ch32", "expected", "checks.json"), encoding="utf-8") as fh:
        q = json.load(fh)["patient.per_injected_against_quinn"]
    kept = 1.0 - float(data.reg("ch32.patient")["void_fraction_at_uptake"])
    return q["b"] / (q["a"] / kept)


def annual_msv(per_patient_ugy):
    """Annual effective dose (mSv): kerma times E/K for the front of the body."""
    return annual_mgy(per_patient_ugy) * c.effective_per_kerma("AP")


def annual_mgy(per_patient_ugy):
    w = data.reg("ch35.workflow")
    return per_patient_ugy * w["patients_per_technologist_per_day"] * w["work_days"] / 1000.0
