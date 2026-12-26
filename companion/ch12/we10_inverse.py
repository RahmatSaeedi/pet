"""WE 12-10 (N): inverse kinetics - reactivity from a power history.

A power record is generated with the HRR model: ramp of 0.1 $/s for 5 s,
then constant 0.5 $ for 5 s (synthetic; ledger A-229). Inverse point kinetics
rho = beta + Lambda n'/n - sum lam_i c_i / n, with the c_i integrated from
the record, recovers the reactivity. Cases: clean record; 0.5 % noise;
noise with an 11-point moving average; and the clean record interpreted
with the wrong data set (ENDF/B-VIII.0 U-235).
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, data, endf8, hrr, model
from homayoun.report import Report


def true_rho(t):
    return beta_eff() * np.minimum(0.1 * t, 0.5)


# [start: solve]
def solve():
    p = data.reg("ch12.ik_record")
    k = hrr()
    t = np.arange(0.0, 10.0 + 0.5 * p["dt_s"], p["dt_s"])
    ins = lambda x: float(true_rho(x))  # noqa: E731
    n = model.solve(ins, k, t[-1], t_eval=t, rtol=1e-11, atol=1e-15).n
    rng = np.random.default_rng(p["seed"])
    noisy = n * (1.0 + p["noise_rel"] * rng.standard_normal(len(n)))
    m = p["smooth_pts"]
    smooth = np.convolve(np.pad(noisy, m // 2, mode="edge"), np.ones(m) / m,
                         mode="valid")
    ok = slice(m, len(t) - m)                     # drop the filter edges
    cases = [("clean record", model.inverse_kinetics(t, n, k)),
             ("0.5 % noise", model.inverse_kinetics(t, noisy, k)),
             ("noise, moving average", model.inverse_kinetics(t, smooth, k)),
             ("clean, ENDF/B-VIII.0 set",
              model.inverse_kinetics(t, n, endf8()))]
    rt = true_rho(t) / beta_eff()
    rows = []
    for name, r in cases:
        e = r[ok] / beta_eff() - rt[ok]
        rms = np.sqrt(np.mean(e ** 2))
        rows.append((name, np.abs(e).max() * 100, rms * 100,
                     r[-m - 1] / beta_eff()))
    wrong = cases[-1][1][-m - 1]                  # rho(9.9 s) with the wrong set
    return n[-1], rows, wrong / beta_eff(), wrong / endf8().beta
# [end: solve]


def main():
    n_end, rows, book, own = solve()
    r = Report()
    r.line("Inverse kinetics on a synthetic HRR record")
    r.kv("power ratio at 10 s", n_end, ".3f")
    r.table(["case", "max err c", "rms err c", "rho(9.9 s) $"], rows,
            ["s", ".3f", ".3f", ".4f"])
    r.line("errors in cents of the book dollar; true value 0.5 $ after 5 s")
    r.line()
    r.line("ENDF/B-VIII.0 set at 9.9 s: where the missing cents come from")
    r.kv("its answer in its own dollars", own, ".4f", "$")
    r.kv("missing from 0.5: time constants of the groups", 100 * (0.5 - own), ".1f", "c")
    r.kv("missing from 0.5: different beta (own to book $)", 100 * (own - book), ".1f", "c")
    r.save("companion/ch12/expected/we10_inverse.txt")


if __name__ == "__main__":
    main()
