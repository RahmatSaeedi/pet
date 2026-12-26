r"""Chapter 64, lesson d-hold: work on top of an unseen fault, and checks before and after the cover."""
import math

import common as c
import model as m
from common import Report

W, H = c.WP, c.HD


def main():
    r = Report()
    pc = W["p_catch_at_hold"]
    r.line("LESSON d-hold: pieces set on a slipped jig until it is found")
    r.table(["hold every", "sure to find", "finds with 0.7", "holds per 120"], [[h, (h + 1) / 2, m.units_at_risk(h, pc), 120 // h] for h in W["hold_interval"]], ["d", ".1f", ".1f", "d"])
    r.kv("holds passed without finding, mean", (1 - pc) / pc, ".3f")
    r.kv("every 15, finds with 0.4", m.units_at_risk(15, .4), ".1f")
    a, b = H["p_before_cover"], H["p_after_cover"]
    r.kv("left: one check before the cover, one after", f"{1 - a:.2f}, {1 - b:.2f}")
    r.kv("checks after the cover equal to one before", math.ceil(math.log(1 - a) / math.log(1 - b)), "d")
    r.line("  if one after the cover finds with 0.2, 0.3, 0.5: checks for the same " + ", ".join(f"{math.ceil(math.log(1 - a) / math.log(1 - x) - 1e-9)}" for x in (.2, .3, .5)))
    ps, q, f = H["p_stage"], H["q_common"], H["factor_common"]
    r.kv("three checks, independent", m.escape_indep(ps), ".4f")
    r.kv("  in the common condition", m.escape_indep([f * p for p in ps]), ".4f")
    r.kv("  mixture", m.escape_cc(ps, q, f), ".4f")
    r.kv("  if nobody sees it in the common condition", m.escape_cc(ps, q, 0.0), ".4f")
    r.table(["checks of 0.5", "independent", "common condition blind"], [[n, .5 ** n, m.escape_cc([.5] * n, q, 0.)] for n in (1, 3, 5, 10)], ["d", ".4f", ".4f"])
    r.save(c.out("l_hold"))


if __name__ == "__main__":
    main()
