"""WE 35-6 (M): effect of the voiding schedule on the toy bladder dose.
Output: expected/we6_voiding.txt"""
import common as c
from common import Report, m, data
import l_e_bladder as lb


def main():
    par = dict(data.reg("ch35.bladder"))
    r = Report()
    rows = []
    base = None
    for first in (1.0, 2.0, 4.0):
        for step in (1.0, 2.0, 3.0, 4.0):
            p2 = dict(par)
            p2["later_void_interval_h"] = step
            a = lb.a_tilde_s(first, p2)
            base = base or a
            rows.append([first, step, a, a / base])
    r.table(["first (h)", "then every (h)", "A~ (Bq s/Bq)", "vs 1 h/1 h"], rows,
            [".0f", ".0f", ".1f", ".3f"])
    # [start: solve]
    a_ref = lb.a_tilde_s(2.0, par)
    p3 = dict(par)
    p3["later_void_interval_h"] = 1.0
    a_hyd = lb.a_tilde_s(1.0, p3)
    # [end: solve]
    r.line()
    r.kv("reference (2 h, then 3 h) A~", a_ref, ".1f")
    r.kv("frequent voiding (1 h, then 1 h) A~", a_hyd, ".1f")
    r.kv("frequent / reference - 1 (base: reference)", a_hyd / a_ref - 1, ".4f")
    r.kv("reference / frequent - 1 (base: frequent)", a_ref / a_hyd - 1, ".4f")
    r.line()
    r.line("sensitivity of A~ (2 h first void) to the urinary fraction f")
    for f in (0.10, 0.20, 0.30):
        p4 = dict(par)
        p4["urinary_fraction"] = f
        r.kv(f"f = {f:.2f}", lb.a_tilde_s(2.0, p4), ".1f")
    r.save("companion/ch35/expected/we6_voiding.txt")


if __name__ == "__main__":
    main()
