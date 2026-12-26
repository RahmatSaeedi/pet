"""Lesson sec-ch41-e-vmodel: the V-model as an escape matrix; a defect injected at a
high level meets mostly mismatched tests on the way up (A-806).
Output: expected/l_e_vmodel.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("vmodel")
    r = Report()
    r.line("escape of defects through the right leg of the V (teaching model)")
    r.line()
    # [start: solve]
    order = [3, 2, 1, 0]
    esc, found = m.v_escape(v["inject_share"], v["e_diag"], v["e_off"], order)
    r.line("injected at   share  caught by test:  build  detail"
           "   arch  system  escape")
    names = ["need/system", "architecture", "detail", "build"]
    for i, nm in enumerate(names):
        row = "".join(f"{x:8.3f}" for x in found[i])
        r.line(f"{nm:<14}{v['inject_share'][i]:6.2f}{'':15}{row}{esc[i]:8.3f}")
    tot_esc = sum(esc)
    r.line()
    r.kv("total escape (share of all defects)", tot_esc, ".4f")
    for i, nm in enumerate(names):
        r.kv("escape within level " + nm, esc[i] / v["inject_share"][i], ".4f")
    r.kv("share of escapes that came from need+arch",
         (esc[0] + esc[1]) / tot_esc, ".3f")
    # [end: solve]
    r.save("companion/ch41/expected/l_e_vmodel.txt")
    return esc, found


if __name__ == "__main__":
    main()
