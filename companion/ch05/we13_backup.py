"""WE 5-9 (D): sizing the regional backup for an on-site cyclotron failure.

If the on-site FDG chain fails, a backup batch from the regional supplier
must arrive 15 min before the first campus injection and carry the whole
campus day (Chapter 1 schedule). The backup arrives already released, so
only the syringe fraction applies after arrival (no second QC sample).
Activity needed at arrival (eq-ch01-batch-sum), at the backup's dispatch
(transport decay), at the supplier's EOB (A-009 chain factor to release),
the latest time to call the backup (request-to-arrival lead time counted
back from the ARRIVAL time) and how many such days a year are expected.
"""
from __future__ import annotations

import math

from common import data, load
from homayoun.report import Report


def clock(m: float) -> str:
    m = int(round(m))
    return f"{m // 60:02d}:{m % 60:02d}"


# [start: solve]
def solve():
    ch1, we2 = load(1, "model"), load(1, "we2_batches")
    n, times, a_inj, _, one, _ = we2.solve()
    th = data.half_life("F-18", "min")
    eta = data.reg("fdg.syringe_eff")             # released product
    t_arr = times[0] - 15.0
    a_arr = ch1.batch_need(times, a_inj, t_arr, th, eta)     # GBq
    t_tr = data.reg("imaging_agents.backup_transport_min")
    a_disp = a_arr * 2.0 ** (t_tr / th)
    lead = data.reg("imaging_agents.backup_lead_time_min")
    a_cyc = data.reg("reliability.daily_availability")["onsite_cyclotron"]
    days = (1 - a_cyc) * data.reg("campus.work_days")
    return (n, times, eta, clock(t_arr), a_arr, a_disp, one[0][3],
            clock(t_arr - lead), days)
# [end: solve]


def eob_equivalent(a_disp: float) -> float:
    """Dispatch activity carried back to the supplier's EOB with the A-009
    chain (transfer + synthesis practical yield + QC sample + decay)."""
    th = data.half_life("F-18", "min")
    t = (data.reg("fdg.transfer_min") + data.reg("fdg.synthesis_min")
         + data.reg("fdg.qc_min") + data.reg("fdg.dispatch_min"))
    eff = (data.reg("fdg.transfer_eff") * data.reg("fdg.synthesis_yield_ndc")
           * data.reg("fdg.qc_eff"))
    # the practical synthesis yield already contains decay in synthesis
    t_decay = t - data.reg("fdg.synthesis_min")
    return a_disp * 2.0 ** (t_decay / th) / eff


def main():
    n, times, eta, t_arr, a_arr, a_disp, own, decide, days = solve()
    th = data.half_life("F-18", "min")
    t0 = times[0] - 15.0
    r = Report()
    r.kv("campus FDG patients on a backup day", n, "d")
    r.kv("first injection, interval", f"{clock(times[0])}, "
         f"{times[1] - times[0]:.1f} min")
    r.kv("syringe fraction after arrival", eta, ".2f")
    r.kv("first terms a_inj/eta*2^(dt/T), GBq", " ".join(
        f"{0.25 / eta * 2 ** ((t - t0) / th):.4f}" for t in times[:3]))
    r.kv("backup must arrive by", t_arr)
    r.kv("activity needed at arrival", a_arr, ".2f", "GBq")
    r.kv("activity at the backup's dispatch", a_disp, ".1f", "GBq")
    r.kv("same, carried back to supplier EOB", eob_equivalent(a_disp),
         ".0f", "GBq")
    r.kv("own A_EOS for the same day (Ch 1)", own, ".1f", "GBq")
    r.kv("latest call to the backup supplier", decide)
    r.kv("expected backup days per year", days, ".1f")
    r.save("companion/ch05/expected/we13_backup.txt")


if __name__ == "__main__":
    main()
