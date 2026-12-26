"""WE 41-1: decompose a mission requirement into the requirement on the target: the
activity at the end of bombardment that serves one batch of patients. Inputs: register
groups pet, fdg (tags b/c) and half-life of F-18 (a). Output: expected/we1_decomp.txt"""
import math
import common as c
from common import Report, data


def chain():
    lam = math.log(2) / data.half_life("F-18", "min")
    sc, hrs, av, slot = (data.reg("pet." + k) for k in ("scanners", "day_hours", "availability", "slot_min"))
    f = {k: data.reg("fdg." + k) for k in ("admin_activity_MBq", "transfer_min", "transfer_eff", "synthesis_yield_ndc",
                                           "qc_min", "qc_eff", "dispatch_min", "syringe_eff", "onsite_transfer_min")}
    nb = c.reg("allocation")["batches_per_day"]
    per_day = sc * math.floor(hrs * av * 60 / slot)
    per_batch = per_day / nb
    return lam, sc, slot, f, nb, per_day, per_batch


def main():
    lam, sc, slot, f, nb, per_day, per_batch = chain()
    r = Report()
    r.line("requirement decomposition: patients per day -> activity at EOB")
    # [start: solve]
    r.kv("patients per scanner per day", per_day // sc, "d")
    r.kv("patients per day", per_day, "d")
    r.kv("patients per batch", per_batch, ".1f")
    # patients are injected at the slot interval, alternating scanners
    n = int(math.ceil(per_batch))
    t_first = (f["transfer_min"] + f["qc_min"] + f["dispatch_min"]
               + f["onsite_transfer_min"])
    gains = (f["transfer_eff"] * f["synthesis_yield_ndc"] * f["qc_eff"]
             * f["syringe_eff"] * math.exp(-lam * t_first))
    r.kv("retained fraction EOB -> first syringe", gains, ".4f")
    need = 0.0
    for k in range(n):
        t_k = (k // sc) * slot            # minutes after the first injection
        need += f["admin_activity_MBq"] * math.exp(lam * t_k)
    r.kv("activity at injection summed over the batch", need, ".1f", "MBq")
    eob = need / gains
    r.kv("required activity at EOB per batch", eob / 1000, ".3f", "GBq")
    r.kv("required activity at EOB per day", nb * eob / 1000, ".3f", "GBq")
    # [end: solve]
    r.kv("lambda F-18", lam * 60, ".5f", "1/h")
    r.kv("first-syringe delay after EOB", t_first, ".0f", "min")
    r.save("companion/ch41/expected/we1_decomp.txt")
    return per_day, per_batch, gains, need, eob


if __name__ == "__main__":
    main()
