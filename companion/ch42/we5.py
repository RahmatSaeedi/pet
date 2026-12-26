"""WE 42-5 (E): GIS-layer MCDA site selection (fictional): three cells scored by hand."""
from __future__ import annotations

import numpy as np

import common as c
import l_mcda as lm

Report = c.Report


def main():
    r = Report()
    F, X, Y = lm.layers()
    K = c.MC
    w = np.array([K["w_seis"], K["w_flood"], K["w_pop"], K["w_water"], K["w_access"]])
    ok = (F[:, 0] <= K["excl_pga_g"]) & (F[:, 1] >= K["excl_flood_m"])
    Fk, idx = F[ok], np.where(ok)[0]
    lo, hi = Fk.min(0), Fk.max(0)
    r.line("candidates after exclusion: %d of %d" % (ok.sum(), len(ok)))
    r.line("column minimum: " + ", ".join(f"{v:.3f}" for v in lo))
    r.line("column maximum: " + ", ".join(f"{v:.3f}" for v in hi))
    s = lm.score(Fk, w)
    order = np.argsort(-s)
    pick = [order[0], order[1], order[len(order) // 2]]
    for k in pick:
        z = (Fk[k] - lo) / (hi - lo)
        z = np.where(lm.BENEFIT, z, 1 - z)
        r.line()
        r.line(f"cell ({X[idx[k]]:.1f}, {Y[idx[k]]:.1f}) km: raw " + ", ".join(f"{v:.3f}" for v in Fk[k]))
        r.line("  utility (0 worst, 1 best): " + ", ".join(f"{v:.3f}" for v in z))
        r.line("  weighted terms: " + ", ".join(f"{a:.4f}" for a in z * w) + f"  sum = {float((z * w).sum()):.4f}")
    c.publish(we5_scores=[float(s[k]) for k in pick], we5_lo=[float(v) for v in lo], we5_hi=[float(v) for v in hi])
    r.save(c.out("we5"))


if __name__ == "__main__":
    main()
