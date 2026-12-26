r"""Lesson d-hot: the activity the suite holds through the day, for different numbers of deliveries.
One vial per delivery serves the next block of injections; a delivery arrives a fixed lead before the
first injection of its block.  Chapter 61 owns what a delivery costs; this lesson owns what it leaves
standing in the building."""
import numpy as np

import common as c
import model as m

NPD = c.base_params()["n_per_scanner"]
NS = c.PET_SCANNERS
HL = c.HL_F18_MIN
SYR = c.HOT["syringe_MBq_at_injection"]
OVF = c.HOT["overfill_factor"]
T0 = c.HOT["first_injection_clock_min"]
LEAD = c.HOT["delivery_lead_min"]
SLOT = c.ACQ + c.OVERHEAD
STAY = c.UPTAKE + SLOT                 # from injection to the end of the scan slot
inj = sorted(T0 + k * SLOT + s * SLOT / NS for s in range(NS) for k in range(NPD))
GRID = np.arange(T0 - 120.0, T0 + 660.0, 0.5)


# [start: inventory]
def blocks(n):
    """n deliveries; block b gets the vial arriving LEAD min before it."""
    parts = np.array_split(np.arange(len(inj)), n)
    out = []
    for b in parts:
        times = [inj[i] for i in b]
        t0 = times[0] - LEAD
        out.append((t0, times,
                    m.vial_activity_needed(times, SYR, t0, HL, OVF)))
    return out


def inventory(n):
    vial = np.zeros_like(GRID)
    pats = np.zeros_like(GRID)
    for t_d, times, A0 in blocks(n):
        for i, t in enumerate(GRID):
            if t >= t_d:
                drawn = sum(SYR * 0.5 ** ((t - ti) / HL)
                            for ti in times if ti <= t)
                vial[i] += max(0.0, A0 * 0.5 ** ((t - t_d) / HL) - drawn)
    for ti in inj:
        pats += np.where((GRID >= ti) & (GRID <= ti + STAY),
                         SYR * 0.5 ** ((GRID - ti) / HL), 0.0)
    return vial, pats
# [end: inventory]


def peaks(n):
    """Largest vial and the building peak (GBq) for n deliveries."""
    bl = blocks(n)
    vial, pats = inventory(n)
    return max(b[2] for b in bl) / 1000.0, float((vial + pats).max()) / 1000.0


r = c.Report()
r.kv("F-18 half-life (book data)", HL, ".3f", "min")
r.kv("patients per day", len(inj), "d")
r.kv("first / last injection (min of day)", f"{inj[0]:.1f} / {inj[-1]:.1f}")
r.kv("delivery lead before a block", LEAD, ".0f", "min")
r.kv("syringe at injection", SYR, ".0f", "MBq")
r.kv("overfill factor", OVF, ".2f")
r.line()
rows = []
for n in c.HOT["deliveries_sweep"]:
    bl = blocks(n)
    ordered = sum(b[2] for b in bl)
    vial, pats = inventory(n)
    tot = vial + pats
    k = int(np.argmax(tot))
    rows.append((n, ordered / 1000.0, SYR * len(inj) / ordered, max(b[2] for b in bl) / 1000.0,
                 tot[k] / 1000.0, pats.max() / 1000.0))
r.table(["n deliv", "ordered GBq", "used share", "max vial", "peak bldg", "peak pat"],
        [list(x) for x in rows], ["d", ".3f", ".3f", ".3f", ".3f", ".3f"])
r.line()
n2 = 2
bl = blocks(n2)
vial, pats = inventory(n2)
tot = vial + pats
k = int(np.argmax(tot))
r.kv("two deliveries: vial 1 arrives at clock min", bl[0][0], ".1f")
r.kv("two deliveries: vial 2 arrives at clock min", bl[1][0], ".1f")
r.kv("peak in building", tot[k] / 1000.0, ".3f", "GBq")
r.kv("  at clock minute", GRID[k], ".1f")
r.kv("  vial part", vial[k] / 1000.0, ".3f", "GBq")
r.kv("  patient part", pats[k] / 1000.0, ".3f", "GBq")
kp = int(np.argmax(pats))
r.kv("patient peak at clock minute", GRID[kp], ".1f")
r.kv("patients in the building then", int(sum(1 for ti in inj if ti <= GRID[kp] <= ti + STAY)), "d")
r.kv("last vial remainder (reserve)", vial[np.searchsorted(GRID, inj[-1] + 1.0)], ".1f", "MBq")
r.kv("Chapter 32 air-kerma constant F-18", c.ho(32, "gammaK.F-18"), ".4f", "uGy m2/(MBq h)")
g1 = c.ho(32, "gammaK.F-18") * SYR
r.kv("one syringe, 1 m, no body", g1, ".2f", "uGy/h")
r.kv("largest vial, 1 m, no shield", c.ho(32, "gammaK.F-18") * max(b[2] for b in bl), ".0f", "uGy/h")
r.kv("Chapter 34 bare finger dose per syringe", c.ho(34, "dispensing.finger_dose_per_syringe_unshielded"), ".1f", "uGy")
c.save(r, "l_hot")
