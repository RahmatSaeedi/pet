r"""DS-X, tasks 1 and 2: the day of the hospital batch, and one delay put at six places of it.

Clock: minutes after the PLANNED end of bombardment (10:00).  Rules (printed in the studio): every patient gets the full dose; three vials,
each filled for its own hospital with the residue of Chapter 60; a delay makes all later work and all later appointments slide; until the
vials are filled the campus may divide the solution anew, afterwards not; whoever finds no full dose loses the appointment.
Everything is read by name from Chapters 1, 28 to 30 and 57 to 61; no printed row is read.  Nothing here is a design value.
Run from the project root:  python -X utf8 companion/ch61/ds10_day.py"""
import math

import common as c

R = c.data.reg
T = c.T_F_MIN
DL, CH = R("ds10.delay"), R("ds10.changes")
LINE = R("rpharm58.batch_line")
STAGE = dict(zip(LINE["stage_names"], LINE["stage_min"]))
DOOR = float(sum(LINE["stage_min"]))                                 # 90 min, end of bombardment to the door
FILLED = STAGE["transfer"] + STAGE["synthesis"] + STAGE["dispense"]
RESIDUE = float(R("pet60.hot_lab")["overfill_factor"])
DOSE = c.DSC["dose_MBq_at_injection"] / 1000.0                       # GBq
NAMES = ("الف", "ب", "ج")
HOSP = [(float(c.HOSP[k][1]), int(c.HOSP[k][2])) for k in ("h_a", "h_b", "h_c")]     # road min, patients
PREP, GAP = float(c.HOSP_FIRST), float(c.HOSP_SLOT)
BASE = dict(hosp=HOSP, prep=PREP, gap=GAP, T=T, D=float(DL["base_min"]))
CURRENT = c.hv(29, "liquid.F18.EOB_at_run") / c.hv(29, "liquid.F18.EOB_per_uA")     # uA on one target
SAT = c.hv(29, "liquid.F18.saturation_per_uA") * CURRENT                            # GBq
EPS = 1e-9
PLACES = ("before", "beam", "cell", "tests", "road", "ward")


# [start: rule]
def offsets(q):
    """Minutes from the door to every injection, one list per hospital."""
    return [[road + q["prep"] + q["gap"] * j for j in range(n)] for road, n in q["hosp"]]


def shares(q):
    """What each patient needs at the door, in units of one dose at injection."""
    return [[2 ** (t / q["T"]) for t in v] for v in offsets(q)]


def served(w, A):
    """Most patients that the activity A serves, smallest needs first."""
    k, s = 0, 0.0
    for x in sorted(w):
        s += x
        if s > A * (1 + EPS):
            break
        k += 1
    return k
# [end: rule]


def factor(D, T_=T):
    return 2 ** (-D / T_)


def beam_min(A_GBq):
    """Beam time (min) on one target at the current of Chapter 29's run."""
    return -math.log(1 - A_GBq / SAT) * T / math.log(2)


def beam_factor(D, b, T_=T):
    """Beam stops for D minutes in the middle, then runs the rest of its b minutes: what is there at the end over the plan."""
    h = 2 ** (-(b / 2) / T_)
    return (h * 2 ** (-D / T_) + 1) / (h + 1)


def lost_by_vial(q, f):
    """Vials already filled; all of them come to the factor f."""
    return [len(v) - served(v, f * sum(v)) for v in shares(q)]


def lost_anew(q, f):
    """Not filled yet: the rest is divided anew so that most patients are served."""
    w = [x for v in shares(q) for x in v]
    return len(w) - served(w, f * sum(w))


def ward_lost(v, k0, f):
    """Delay in the hospital after k0 injections: only the later ones."""
    rest = v[k0:]
    return len(rest) - served(rest, f * sum(rest))


def day(q=BASE, b=None, which=1, k0=int(DL["injected_before"])):
    """{place: (activity left over plan, appointments lost, patient-minutes waited)} for the delay q['D']; which = hospital of the late van."""
    D, f = q["D"], factor(q["D"], q["T"])
    n = sum(h[1] for h in q["hosp"])
    v = shares(q)[which]
    fb = beam_factor(D, b, q["T"])
    a, z, w = lost_anew(q, fb), lost_anew(q, f), sum(lost_by_vial(q, f))
    r, s = len(v) - served(v, f * sum(v)), ward_lost(v, k0, f)
    return dict(before=(1.0, 0, n * D), beam=(fb, a, (n - a) * D), cell=(f, z, (n - z) * D), tests=(f, w, (n - w) * D),
                road=(f, r, (len(v) - r) * D), ward=(f, s, (len(v) - k0 - s) * D))


# ---- the batch with exactly what 18 patients need ---------------------------------
KEEP = c.hv(58, "line.activity_at_door_GBq") / (LINE["A_eob_MBq"] / 1000.0)     # door over end of bombardment, chemistry and 90 min
VIALS = [RESIDUE * DOSE * sum(v) for v in shares(BASE)]                         # GBq at the door
NEED = sum(VIALS)
EOB = NEED / KEEP
BEAM = beam_min(EOB)


def activity(t):
    """Total activity (GBq) at minute t after the end of bombardment, exact batch; the loss of the synthesis is taken at its end."""
    a = EOB * factor(t)
    return a if t < STAGE["transfer"] + STAGE["synthesis"] else a * KEEP / factor(DOOR)


def clock(t):
    m = round(600 + t)
    return f"{m // 60}{{:}}{m % 60:02d}"


# ---- the person at three places, air kerma for ONE more minute ---------------------
K1 = c.values("lessons")["K1_scatter"] / (c.PK["A_dispatch_MBq"] / 1000.0)      # uGy/h per GBq, 1 m from the surface of the cask
TAU = T / math.log(2) * (1 - factor(c.DRV["trip_min"]))                         # effective minutes of one trip
SEAT = 60 * c.values("lessons")["drv_scatter"] / (c.PK["A_dispatch_MBq"] / 1000.0) / TAU     # uGy/h per GBq at the seat of the driver


def person():
    """uGy per minute, always for the activity at the START of the stage, the column beside it.  cell: at Chapter 57's distance behind its
    wall with scatter; packages: 1 m from the surface of each of the three; driver: seat of Chapter 61, van B."""
    cell = c.P57_UGY_H * activity(0) / (c.BATCH57_MBQ / 1000.0) / 60
    return dict(cell=cell, pack=K1 * activity(DOOR - STAGE["pack"]) / 60, driver=SEAT * VIALS[1] / 60)


def main():
    r = c.Report()
    r.line("DS-X task 1: the batch filled to exactly the need")
    r.kv("vials at the door", ", ".join(f"{x:.3f}" for x in VIALS), "", "GBq")
    r.kv("sum at the door; at end of bombardment", f"{NEED:.3f}; {EOB:.3f}", "", "GBq")
    r.kv("door over end of bombardment", KEEP, ".5f")
    r.kv("more than Chapter 58's 45.5", 100 * (EOB / 45.5 - 1), ".2f", "%")
    r.kv("current; saturation; beam time", f"{CURRENT:.1f} uA; {SAT:.1f} GBq; {BEAM:.2f} min")
    for t in (0, 5, 20, 35, 49, 75, 90):
        r.kv(f"activity at minute {t}", activity(t), ".2f", "GBq")
    r.kv("largest need of one patient, hospitals A, B, C", ", ".join(f"{RESIDUE * DOSE * v[-1]:.3f}" for v in shares(BASE)), "", "GBq")
    r.kv("one more minute: cell, packages, driver", ", ".join(f"{x:.3f}" for x in person().values()), "", "uGy")
    for n, v in zip("ABC", shares(BASE)):
        r.kv(f"shares of hospital {n} on leaving", ", ".join(f"{RESIDUE * DOSE * x:.2f}" for x in v), "", "GBq")
    r.line()
    r.line("Task 2: one delay at six places: activity left, appointments lost, patient-hours waited")
    for D in (DL["base_min"], *DL["other_min"]):
        x = day(dict(BASE, D=D), BEAM)
        for p in PLACES:
            r.kv(f"{D:.0f} min, {p}", f"{x[p][0]:.4f}   {x[p][1]}   {x[p][2] / 60:.2f} h")
        r.kv("    van A, van B, van C", str(lost_by_vial(BASE, factor(D))))
        r.kv("    missing at the door", NEED * (1 - factor(D)), ".3f", "GBq")
        r.kv("    missing in each vial", ", ".join(f"{x * (1 - factor(D)):.3f}" for x in VIALS), "", "GBq")
    r.save(c.out("ds10_day"))


if __name__ == "__main__":
    main()
