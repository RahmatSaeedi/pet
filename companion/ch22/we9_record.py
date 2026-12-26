"""Extra WE (G): decision record of the chapter's decay-heat and
loss-of-flow teaching basis. Every number is read by name from the other
programs' expected outputs (run them first)."""
import re

import common as c
from homayoun.report import Report


def line_num(name, start, k=0):
    """k-th number after `start` on the first line of expected/name.txt
    that begins with `start` (leading spaces ignored)."""
    with open(c.ROOT_OUT(name), encoding="utf-8") as fh:
        for ln in fh:
            s = ln.strip()
            if s.startswith(start):
                return float(re.findall(r"-?\d+\.?\d*(?:e[+-]?\d+)?", s[len(start):])[k])
    raise KeyError(f"{start!r} not in {name}")


def row_num(name, first, col):
    """Column `col` (0 = first number after the row label) of a table row."""
    n = len(first.split())
    with open(c.ROOT_OUT(name), encoding="utf-8") as fh:
        for ln in fh:
            p = ln.split()
            if p[:n] == first.split():
                return float(p[n + col])
    raise KeyError(f"{first!r} not in {name}")


r = Report()
r.line("Decision record: decay-heat and LOF teaching basis of Chapter 22")
r.line("Evidence for the three decay-heat options (one Ch 14 cycle, HRR)")
ww_1h = row_num("l_waywigner_c", "1 h", 2)
ww_10s = row_num("l_waywigner_c", "10 s", 2)
ww_1d = row_num("l_waywigner_c", "1 d", 2)
r.table(["option", "check", "value"],
        [["Way-Wigner 0.0622", "WW/summation at 10 s", f"{ww_10s:.3f}"],
         ["", "WW/summation at 1 h", f"{ww_1h:.3f}"],
         ["", "WW/summation at 1 d", f"{ww_1d:.3f}"],
         ["34 groups", "max |fit/sum - 1| (pulse)",
          f"{line_num('dh_groups', 'max |fit/sum - 1| HRR'):.4f}"],
         ["", "1e13 s history, 30 d, groups/sum",
          f"{row_num('l_groups_c', '30 d', 2):.4f}"],
         ["ENDF summation", "mean sum/Dickens (2-1e4 s)",
          f"{line_num('l_validate', 'mean of sum/Dickens'):.3f}"],
         ["", "max |sum - Dickens|/sigma",
          f"{line_num('l_validate', 'largest |sum - Dickens| / sigma'):.2f}"],
         ["", "yield rel. sd at 1 h (linear)",
          f"{row_num('we6_yieldunc', '1 h', 2):.4f}"]],
        ["", "", ""])
r.line()
r.line("Evidence for the history choice (P/P0 after the last cycle)")
r.table(["cooling", "1 cycle", "50 cycles", "ratio"],
        [[lab, row_num("l_cycle", "1", k), row_num("l_cycle", "50", k),
          row_num("l_cycle", "50", k) / row_num("l_cycle", "1", k)]
         for lab, k in (("1 s", 0), ("1 d", 2), ("30 d", 3))],
        ["", ".5f", ".5f", ".3f"])
r.kv("actinides / fission products at 1 d", row_num("l_actinides", "1 d", 3), ".3f")
r.line()
r.line("Evidence for the LOF teaching model (slow benchmark case)")
r.kv("hot-fuel estimate - ANL PARET", row_num("we7_lof", "25 s", 1) -
     row_num("we7_lof", "25 s", 2), ".1f", "K")
r.kv("flow passes zero (dynamic model, 12 MW)", line_num("l_lofphases", "core flow passes zero"), ".2f", "s")
r.kv("flow passes zero (quasi-static, 10 MW, scram 0, W = c)", row_num("l_reversal", "exp 25 s", 0), ".2f", "s")
r.kv("flow passes zero (quasi-static, 12 MW, rods in, W = c^1.143)",
     row_num("l_reversal_b", "12 MW, scram at ins., W=c^n", 0), ".2f", "s")
r.save(c.out("we9_record"))
