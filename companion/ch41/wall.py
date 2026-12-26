"""The running wall of Chapter 41: the concrete wall of the cyclotron room.

Source, distance, dose factor and hours are read from Chapter 34 (its register entries and
keys); the thickness formula is Chapter 34's. Chapter 41 only varies the inputs.
"""
from __future__ import annotations

import math

import common as c
from common import data

W = c.reg("wall")


def inputs():
    """Dose rate without wall (mSv/h), inner distance (cm), length (cm), hours a year."""
    h0 = c.hv(34, "vault.neutron_rate_no_wall")
    return dict(h0=h0, r0=230.0, lam=14.0, hours=1000.0, goal=1.0)


def dose(t, h0, r0, lam, hours):
    """Annual dose (mSv) behind t cm of concrete."""
    return h0 * hours * (230.0 / (r0 + t)) ** 2 * math.exp(-t / lam)      # h0 belongs to 230 cm


def thickness(h0, r0, lam, hours, goal):
    lo, hi = 0.0, 1000.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if dose(mid, h0, r0, lam, hours) > goal:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def with_(**kw):
    x = inputs()
    x.update(kw)
    return thickness(**x)


def last_time(p, k_late, k_early, w):
    """Latest ARRIVAL OF THE ANSWER (months) worth waiting for, against deciding now: p (K_late - K_early) / w."""
    return p * (k_late - k_early) / w


def walls():
    """Wall for each possible length, whole cm: {13: 189, 14: 203, 15: 216, 16: 230}, and its probability."""
    t = {round(la): round(with_(lam=la)) for la in W["lambda_cm"]}
    return t, {round(la): p for la, p in zip(W["lambda_cm"], W["judgment"])}


def four_ways(price=None):
    """Mean cost (working days) of the four ways as (rework, waiting, extra concrete over 203 cm).
    Every way pays for the concrete that is finally there; a wall that is too thin is rebuilt to the
    thickness needed. A wall thicker than needed is not made thinner."""
    c1 = W["extra_concrete_days_per_cm"] if price is None else price
    cd = W["change_days"]
    t, p = walls()
    t0 = t[14]
    out = {}
    for built in (t0, t[16], t[15]):
        late = sum(p[k] for k in t if t[k] > built) * cd["concrete"]
        out[f"{built} now"] = (late, 0.0, c1 * sum(p[k] * (max(built, t[k]) - t0) for k in t))
    early = sum(p[k] for k in t if t[k] > t0) * cd["drawings"]
    out["wait"] = (early, W["answer_month"] * W["wait_pour_days_per_month"], c1 * sum(p[k] * (max(t0, t[k]) - t0) for k in t))
    return out


def thinner_saving(price=None):
    """Waiting only: if the length is 13 cm the wall may be drawn again, thinner."""
    c1 = W["extra_concrete_days_per_cm"] if price is None else price
    t, p = walls()
    return p[13] * ((t[14] - t[13]) * c1 - W["change_days"]["drawings"])


def even_price(with_saving):
    """Days per cm at which 216 cm now costs as much as waiting (both costs are linear in the price)."""
    def gap(c1):
        f = four_ways(c1)
        return sum(f["wait"]) - (thinner_saving(c1) if with_saving else 0.0) - sum(f["216 now"])
    a, b = gap(0.0), gap(1.0)
    return a / (a - b)
