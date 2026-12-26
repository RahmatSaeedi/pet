r"""DS-X, the old count: twenty doses a day from 1, 2, 4, 5, 10 or 20 batches, and what that comparison leaves out.

The first draft of the studio said "one batch needs ten times the activity of twenty batches".  The numbers stay (handover.py publishes them
and Chapter 70 reads one); here they get what was missing: beam minutes, synthesis lines, and the activity left behind in every batch.
The list of producer keys at the end only checks that the names still exist; the studio prints no interface table any more.
Every value is read by name from its owner.  Run from the project root:  python -X utf8 companion/ch61/ds10.py"""
import json
import math
import os

import common as c

LF, T = c.LAM_F, c.T_F_MIN
D, TL = c.DSC, c.data.reg("rpharm58.timeline")
DOSE, N = D["dose_MBq_at_injection"], D["doses_per_day"]
FIRST = c.DSP["pack_min"] + c.DSP["load_van_min"] + c.HOSP["h_b"][1] + c.DSP["first_injection_after_arrival_min"]     # min after closing
LAB = float(sum(TL["stage_min"][:4]))                                          # transfer, synthesis, dispensing, tests
KEEP = float(TL["process_eff"]) * (1.0 - D["loss_other_fraction"])
SAT = c.hv(29, "liquid.F18.saturation_per_uA") * c.hv(29, "liquid.F18.EOB_at_run") / c.hv(29, "liquid.F18.EOB_per_uA")    # GBq, one target
PLANS = (1, 2, 4, 5, 10, 20)
KEYS = [(29, "liquid.F18.EOB_at_run"), (32, "gammaK.F-18"), (34, "atten.mu_Pb_511keV_total"), (51, "we.room_recovery_s"), (58, "chain.survival"),
        (59, "line.activity_per_m_MBq"), (57, "access.wait_days.F-18_residual"), (30, "assay.dc.u_c_rel"), (43, "delivery.max_transit"),
        (60, "rooms.little_mean_occupied"), (60, "hotlab.peak_building_GBq.deliveries_3")]
OWN = 2                                                                        # two rows of the old list were this chapter's own values


def row(nb, slot=30.0):
    """[batches, doses each, MBq at closing, GBq at EOB per batch, per day, beam minutes per day at the current of Chapter 29]."""
    per = N // nb
    close = sum(DOSE * math.exp(LF * (FIRST + slot * k)) for k in range(per))
    eob = close * math.exp(LF * LAB) / KEEP / 1000.0
    return [nb, per, close, eob, nb * eob, -nb * math.log(1 - eob / SAT) / LF]


ROWS = [row(n) for n in PLANS]
RATIO = ROWS[0][4] / ROWS[-1][4]
NO_WAIT = row(1, 0.0)[4] / row(20, 0.0)[4]                                     # the same count with all twenty doses at one moment


def equal_leftover(a, b):
    """GBq left behind in every batch, at end of bombardment, with which plans a and b need the same activity."""
    x, y = row(a), row(b)
    return (x[4] - y[4]) / (b - a)


def main():
    r = c.Report()
    r.line("Twenty doses of 250 MBq, one every 30 min, first one " + f"{FIRST:.0f} min after closing the vial")
    r.table(["batches", "each", "closing MBq", "EOB/batch GBq", "EOB/day GBq", "beam min/day", "lab h/day"], [x + [x[0] * LAB / 60] for x in ROWS],
            [".0f", ".0f", ".0f", ".3f", ".3f", ".1f", ".1f"])
    r.kv("one batch over twenty", RATIO, ".2f")
    r.kv("the same if all doses are given at one moment", NO_WAIT, ".4f")
    r.kv("left behind per batch that makes 5 and 20 batches equal", equal_leftover(5, 20), ".2f", "GBq")
    n_ok = sum(1 for ch, k in KEYS if k in c.hand(ch)) + OWN
    r.kv("names of the old interface list that exist", f"{n_ok} of {len(KEYS) + OWN}")
    r.save(c.out("ds10_chain"))
    d = {"chain": {"rows": [x[:5] for x in ROWS], "t0": FIRST, "sum_doses_MBq": N * DOSE, "ratio_1_to_20": RATIO, "no_wait": NO_WAIT},
         "icd_n": len(KEYS) + OWN, "icd_ok": n_ok, "icd_pend": len(KEYS) + OWN - n_ok}
    with open(os.path.join(c.HERE, "expected", "ds10.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
