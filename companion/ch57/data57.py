r"""Walls with the PRINTED lead build-up factors of NUREG/CR-5740 (moments method; read in data/nuclear.d/ch33.yml),
as a check of our own Monte Carlo factors.  Interpolation: ln B linear in mean free paths (B = 1 at 0) and in ln E;
lines below 0.5 MeV take the 0.5 MeV column (it is the lowest one we hold), so for I-131 only the 637 keV group is tested well."""
import math

import numpy as np

import common as c
import model as m

T3 = c.data.nuclear()
T3 = next(v["nureg5740"] for v in T3.values() if isinstance(v, dict) and "nureg5740" in v) if "nureg5740" not in T3 else T3["nureg5740"]
X = T3["exposure_buildup"]
MFP = np.array([0.0] + list(X["mfp"]), float)
COL = {float(k): np.log([1.0] + list(v)) for k, v in X["lead"].items()}
mu0 = c.mu_nocoh("lead")


def B(E, mfp):
    e = sorted(COL)
    y = [float(np.interp(mfp, MFP, COL[q])) for q in e]
    return math.exp(float(np.interp(math.log(E), np.log(e), y)))


def T(kept, x_cm):
    return sum(w * B(E, mu0(E) * x_cm) * math.exp(-mu0(E) * x_cm) for E, w in kept)


def wall(n):
    """mm of lead for the chapter's target."""
    kept, _ = c.weights(n)
    t = m.required_T(c.P_T, c.BATCH_GBQ[n] * 1000, c.GK(n), c.D_OP)
    lo, hi = 0.0, 10.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if T(kept, mid) > t else (lo, mid)
    return 5 * (lo + hi)
