"""Lesson sec-ch43-d-cascade: pressure cascade as a potential; loop closure.
Difference-constraint solution for three steps, with and without a sink
(A-847). Chapter 51 owns air flows and sizing. Output: expected/l_d2_cascade.txt"""
import common as c
from common import Report, m


def main():
    pc = c.m.reg("pressure_cascade")
    r = Report()
    r.kv("door limit |dp|", pc["max_drop_Pa"], ".1f", "Pa")
    r.line("rooms: " + " ".join(pc["rooms"]) + "  (+ SINK where stated)")
    r.line()
    # [start: solve]
    rows = []
    for step in (10.0, pc["step_Pa"], 15.0):
        for sink in (False, True):
            ok, rng, doors = c.m.cascade_ranges(step, sink)
            if not ok:
                yn = "yes" if sink else "no"
                rows.append([step, yn, "INFEASIBLE", "-", "-"])
                continue
            key = ("DISP", "SINK") if sink else ("DISP", "RADC")
            lo, hi = rng[key]
            yn = "yes" if sink else "no"
            rows.append([step, yn, "feasible", lo, hi - lo])
    # [end: solve]
    r.table(["step Pa", "sink", "verdict", "dp DISP-door min", "slack Pa"], rows,
            [".1f", "", "", ".1f", ".1f"])
    r.line("(door DISP-RADC without a sink; DISP-SINK with one; slack = max - min)")
    r.line()
    r.line("loop LOBBY-GOWN-PREP-DISP-RADC-LOBBY by hand, step s:")
    for s in (10.0, 12.5, 15.0):
        r.kv(f"  s = {s}: required DISP-RADC drop 4s", 4 * s, ".1f", "Pa")
    r.line()
    ok, rng, doors = c.m.cascade_ranges(12.5, True)
    r.line("step 12.5 with sink: feasible ranges of every door (Pa)")
    for (a, b), (lo, hi) in rng.items():
        r.line(f"  {a:6s}-{b:6s} {lo:6.1f} .. {hi:6.1f}")
    r.save(c.OUT + "l_d2_cascade.txt")
    # one feasible pressure set for the figure: minimal potentials from EXT = 0
    import numpy as np
    st = pc["step_Pa"]
    p_ = {"EXT": 0.0, "LOBBY": st, "GOWN": 2 * st, "PREP": 3 * st, "DISP": 4 * st}
    p_["QC"] = 2 * st
    p_["CELL"] = p_["DISP"] - st
    p_["RADC"] = p_["LOBBY"] - 2 * st
    p_["SINK"] = (p_["DISP"] + p_["RADC"]) / 2
    mx = pc["max_drop_Pa"]
    assert all(abs(p_[a] - p_[b]) <= mx for a, b in [("EXT", "LOBBY"), ("LOBBY", "GOWN"),
               ("GOWN", "PREP"), ("PREP", "DISP"), ("DISP", "CELL"), ("LOBBY", "QC"),
               ("LOBBY", "RADC"), ("DISP", "SINK"), ("SINK", "RADC")])
    assert p_["LOBBY"] - p_["EXT"] >= st and p_["QC"] - p_["LOBBY"] >= st and p_["QC"] <= p_["GOWN"]
    assert p_["LOBBY"] - p_["RADC"] >= st and p_["DISP"] - p_["CELL"] >= st
    from homayoun.report import write_csv
    write_csv("diagrams/data/ch43-cascade.csv", ["order", "room", "p"],
              [[k, n, p_[n]] for k, n in enumerate(["RADC", "SINK", "EXT", "LOBBY", "QC", "GOWN", "PREP", "CELL", "DISP"])], ".6g")


if __name__ == "__main__":
    main()
