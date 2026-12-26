"""Lessons c-basis, c-inputs, f-last and the puzzle: every number of the wall.
Output: expected/l_wall.txt"""
import math
import common as c
import wall as w
from common import Report, data

NAMES = {"h0": "source or dose factor", "hours": "beam hours", "goal": "goal", "r0": "distance", "lam": "attenuation length"}


def need_hours():
    """Beam hours a year that the need of 18 patients a day asks for (two targets, 50 uA each)."""
    eob = c.hv(41, "we1.eob_activity_per_day_GBq")
    a_sat = c.hv(29, "liquid.F18.saturation_per_uA") * 100.0
    lam = math.log(2) / (data.half_life("F-18", "min") / 60)
    batch = eob / 2
    t = -math.log(1 - batch / a_sat) / lam
    return batch, a_sat, t * 60, 2 * t * w.W["beam_days_per_year"]


def main():
    r = Report()
    x = w.inputs()
    t0 = w.with_()
    r.line("the wall of the cyclotron room, base case")
    r.kv("dose rate without wall", x["h0"], ".0f", "mSv/h")
    r.kv("thickness", t0, ".2f", "cm")
    b, s, tb, hy = need_hours()
    r.kv("one batch", b, ".2f", "GBq")
    r.kv("saturation activity, 100 uA", s, ".1f", "GBq")
    r.kv("beam time of one batch", tb, ".2f", "min")
    r.kv("beam hours a year for the need", hy, ".2f", "h")
    r.kv("1000 h over that", 1000 / hy, ".1f")
    r.kv("wall for the need only", w.with_(hours=hy), ".1f", "cm")
    for h in (500, 2000):
        r.kv(f"wall for {h} h", w.with_(hours=h), ".1f", "cm")
    r.line()
    r.line("one input 10 % less favourable: wall (cm), change, dose behind the base wall")
    for k in ("h0", "hours", "goal", "r0", "lam"):
        f = 0.9 if k in ("goal", "r0") else 1.1
        y = dict(x)
        y[k] = x[k] * f
        t = w.thickness(**y)
        g = y.pop("goal")
        d = w.dose(t0, **y) / g
        up, dn = dict(x), dict(x)
        up[k], dn[k] = x[k] * math.exp(1e-4), x[k] * math.exp(-1e-4)
        S = (math.log(w.thickness(**up)) - math.log(w.thickness(**dn))) / 2e-4
        r.line(f"{NAMES[k]:<24}{f:5.1f}{t:9.2f}{t - t0:+8.2f}{d:8.3f}   S = {S:+.4f}")
    r.line()
    r.line("the four lengths: wall, dose behind 203 cm over goal")
    acc = 0.0
    for lam, p in zip(w.W["lambda_cm"], w.W["judgment"]):
        t = w.with_(lam=lam)
        acc += p
        r.line(f"{lam:5.1f}  p {p:.1f}  wall {t:7.2f}  dose {w.dose(202.9, x['h0'], x['r0'], lam, x['hours']):6.2f}")
    p = sum(q for lam, q in zip(w.W["lambda_cm"], w.W["judgment"]) if lam > 14)
    r.kv("chance that the wall is too thin", p, ".2f")
    r.line()
    cd = w.W["change_days"]

    r.line("pour (all in working days)")
    r.line("four ways, the same costs in each: rework, waiting, extra concrete")
    ways = w.four_ways()
    for k, v in ways.items():
        r.line(f"{k:<16}{v[0]:7.1f}{v[1]:7.1f}{v[2]:7.1f}   sum {sum(v):6.1f}")
    r.kv("waiting, thinner wall redrawn too", sum(ways["wait"]) - w.thinner_saving(), ".1f")
    for name, save in (("without", False), ("with", True)):
        r.kv(f"days/cm at which 216 = wait, {name} that saving", w.even_price(save), ".2f")
    wp = w.W["wait_pour_days_per_month"]
    base = sum(ways["wait"]) - ways["wait"][1]
    r.kv("waiting without the wait itself", base, ".1f")
    for k in ("203 now", "230 now", "216 now"):
        r.kv(f"last arrival worth waiting for, against {k}", (sum(ways[k]) - base) / wp, ".2f", "months")
    lim = w.last_time(1.0, cd["concrete"], cd["drawings"], wp)
    r.kv("pour, limit over p", lim, ".1f", "months")
    r.kv("pour, p at which month 4 is the limit", w.W["answer_month"] / lim, ".3f")
    r.kv("pour, r at which month 4 is the limit", w.W["answer_month"] / (p * lim), ".3f")
    r.kv("drawing, limit over p", w.last_time(1.0, cd["drawings"], cd["paper"], w.W["wait_drawing_days_per_month"]), ".3f", "months")
    r.kv("drawing, limit if a month costs 10 days", w.last_time(p, cd["drawings"], cd["paper"], 10.0), ".2f", "months")
    for lam in (15.0, 16.0):
        h = x["hours"] * x["goal"] / w.dose(202.86, x["h0"], x["r0"], lam, x["hours"])
        r.kv(f"hours for 1 mSv behind 203 cm, lambda {lam:.0f}", h, ".0f", f"h, {h / hy:.1f} times the need")
    r.kv("factor 3 on the source", 13.15 * math.log(3), ".1f", "cm")
    tl = w.last_time(p, cd["drawings"], cd["paper"], w.W["wait_drawing_days_per_month"])
    r.kv("last useful month, drawings", tl, ".3f")
    r.kv("  the same in days", tl * 30, ".1f")
    r.kv("drawing now: p x 20", p * cd["drawings"], ".1f")
    r.kv("drawing after the answer", w.W["answer_month"] * w.W["wait_drawing_days_per_month"], ".0f")

    d = c.reg("drain")
    r.line()
    r.line("the drain")
    r.kv("decide now", d["p_wrong"] * d["change_later_days"], ".1f")
    r.kv("wait", d["answer_month"] * d["wait_days_per_month"] + d["p_wrong"] * d["change_now_days"], ".1f")
    r.kv("last useful month", w.last_time(d["p_wrong"], d["change_later_days"], d["change_now_days"], d["wait_days_per_month"]), ".2f")
    r.kv("last useful month against two drains", (d["spare_days"] - d["p_wrong"] * d["change_now_days"]) / d["wait_days_per_month"], ".2f")
    r.save("companion/ch41/expected/l_wall.txt")


if __name__ == "__main__":
    main()
