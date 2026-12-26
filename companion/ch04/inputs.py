"""Chapter 4 inputs, read from the data files (one place for every key)."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402

LN2 = math.log(2.0)


def lam_of(name: str, unit: str) -> float:
    """Decay constant of a nuclide in 1/unit."""
    return LN2 / data.half_life(name, unit)


def br(name: str, mode: str) -> float:
    return data.branch(name, mode)


def mo99_scheme():
    """(beta [(level, I)], beta_unc, gammas [Gamma], gamma_unc, target)."""
    s = data.nuclear()["level_schemes"]["Mo-99"]
    beta = [(float(b["level_keV"]), float(b["I_pct"])) for b in s["beta"]]
    bunc = [float(b["unc"]) for b in s["beta"]]
    gam = [model.Gamma(float(g["E_keV"]), float(g["I_pct"]), float(g["from_keV"]),
                       float(g["to_keV"]), float(g["alpha"])) for g in s["gammas"]]
    gunc = [float(g["unc"]) for g in s["gammas"]]
    return beta, bunc, gam, gunc, float(s["target_level_keV"])


def b_mo_tc() -> float:
    """Working total feeding fraction Mo-99 -> Tc-99m (normalised propagated
    estimate from the ENSDF level scheme, WE 4-6)."""
    beta, _, gam, _, target = mo99_scheme()
    return model.feeding_estimates(beta, gam, target)["propagated_norm"] / 100.0


def hhmm(text: str) -> float:
    h, m = text.split(":")
    return 60.0 * int(h) + int(m)


def clock(minutes: float) -> str:
    m = int(round(minutes))
    return f"{m // 60:02d}:{m % 60:02d}"


def ga_patients_per_year() -> tuple[float, float]:
    """Ga-68 planning need from Chapter 1's indications (NET + prostate)."""
    pop = data.reg("campus.catchment_population")
    out = []
    for k in ("net", "prostate"):
        i, f, n = data.reg(f"epi.{k}")
        out.append(pop / 1e5 * i * f * n)
    return out[0], out[1]


def ga_patients_per_day() -> int:
    net, pro = ga_patients_per_year()
    days = data.reg("ga68.days_per_week") * data.reg("ga68.weeks_per_year")
    return math.ceil((net + pro) / days)


def ga_injection_times(n: int | None = None) -> list[float]:
    """Injection times (min after midnight) on a Ga-68 day: from the PET
    centre's first injection, one patient per interval (one scanner)."""
    n = n or ga_patients_per_day()
    t0 = hhmm(data.reg("pet.first_injection"))
    dt = data.reg("ga68.injection_interval_min")
    return [t0 + k * dt for k in range(n)]


def ga_chain():
    """(durations, yield_dc, eta_post, a_inj) of the Ga-68 labelling chain."""
    return (list(map(float, data.reg("ga68.elution_to_release_min"))),
            data.reg("ga68.labelling_yield_dc"), data.reg("ga68.post_release_eff"),
            data.reg("ga68.admin_activity_MBq"))


def elution_grid(step: float = 15.0) -> list[float]:
    """Candidate elution times: from the earliest allowed time to the last
    time whose batch is released before the last injection."""
    t0 = hhmm(data.reg("ga68.earliest_elution"))
    last = ga_injection_times()[-1] - sum(ga_chain()[0])
    out, t = [], t0
    while t <= last + 1e-9:
        out.append(t)
        t += step
    return out
