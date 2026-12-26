"""Lesson sec-ch41-c-phases: decisions are closed before the facts are known, and the
rework a wrong decision causes grows with the work already hung on it (A-800).
Output: expected/l_c_phases.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("phases")
    r = Report()
    r.line("rework carried by decisions closed in each design phase")
    r.line()
    # [start: solve]
    parts, tot = m.phase_rework(v["closed_share"], v["knowledge"],
                                v["fan_out"])
    r.line("phase           closed  known  wrong  fan-out  rework")
    for i, nm in enumerate(v["names_en"]):
        w = v["closed_share"][i] * (1 - v["knowledge"][i])
        r.line(f"{nm:<15}{v['closed_share'][i]:6.2f}{v['knowledge'][i]:7.2f}"
               f"{w:7.3f}{v['fan_out'][i]:9d}{parts[i]:8.3f}")
    r.line()
    r.kv("share of decisions later found wrong",
         m.wrong_share(v["closed_share"], v["knowledge"]), ".3f")
    r.kv("expected rework items per decision", tot, ".3f")
    # [end: solve]
    shifted = [0.05, 0.15, 0.50, 0.30]          # 0.10 of the decisions wait one phase
    _, tot2 = m.phase_rework(shifted, v["knowledge"], v["fan_out"])
    r.kv("same, if 0.10 moves conceptual -> prelim.", tot2, ".3f")
    r.kv("saving", 1 - tot2 / tot, ".3f")
    r.save("companion/ch41/expected/l_c_phases.txt")
    return parts, tot, tot2


if __name__ == "__main__":
    main()
