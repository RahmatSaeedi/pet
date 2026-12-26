"""WE 1-10 (G): decision record - one or two FDG batches for the campus day.

The record lists the facts each option produces (all from WE 1-2 and the
register), the patients exposed to a single batch failure, and the busy
hot-cell time; the decision itself is a governance step (sec-ch01-i-raci),
not a computation.
"""
from __future__ import annotations

from inputs import data
from homayoun.report import Report
import we2_batches


# [start: solve]
def solve():
    n, times, a_inj, eta_post, one, two = we2_batches.solve()
    busy = (data.reg("fdg.transfer_min") + data.reg("fdg.synthesis_min")
            + data.reg("fdg.qc_min"))                    # min per batch
    opts = {}
    for name, plan in (("one batch", one), ("two batches", two)):
        opts[name] = {
            "A_EOB total, GBq": sum(p[4] for p in plan),
            "largest batch, GBq": max(p[4] for p in plan),
            "syntheses and QC runs per day": len(plan),
            "hot-cell/QC busy time, min": busy * len(plan),
            "patients lost if one batch fails": max(len(p[0]) for p in plan),
        }
    return n, opts
# [end: solve]


def main():
    n, opts = solve()
    r = Report()
    r.line(f"Decision record facts, campus centre, {n} FDG patients per day")
    r.line()
    keys = list(next(iter(opts.values())))
    def cell(v):
        return f"{v:.1f}" if isinstance(v, float) else f"{v:d}"
    r.table(["criterion", "one batch", "two batches"],
            [[k, cell(opts["one batch"][k]), cell(opts["two batches"][k])] for k in keys],
            ["s", "s", "s"])
    r.save("companion/ch01/expected/we10_decision.txt")


if __name__ == "__main__":
    main()
