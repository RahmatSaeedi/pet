"""WE 1-7 (A): decay-corrected vs non-decay-corrected synthesis yield, and the
error in A_EOB when the two are confused (chain of WE 1-3).

  correct  : stage model with the decay-corrected yield (eq-ch01-stage)
  error 1  : the decay-corrected yield used as if it were the practical one
             in a simple "A_EOS = yield x A_SOS" estimate -> too little activity
  error 2  : the practical yield inside the stage model -> decay counted twice
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import Stage, back_calculate
from homayoun.report import Report
import we3_eob


# [start: solve]
def solve():
    t_s = data.reg("fdg.synthesis_min")
    ndc = data.reg("fdg.synthesis_yield_ndc")
    dc = model.to_decay_corrected(ndc, t_s, TH)
    a_inj = data.reg("fdg.admin_activity_MBq")
    st = we3_eob.stages()
    correct = back_calculate(a_inj, st, TH)
    k = [s.name for s in st].index("synthesis")
    # error 1: practical yield replaced by the decay-corrected one
    e1 = list(st)
    e1[k] = Stage("synthesis", t_s, dc * dc / ndc)   # effective factor dc
    err1 = back_calculate(a_inj, e1, TH)
    # error 2: practical yield in the stage model (decay counted twice)
    e2 = list(st)
    e2[k] = Stage("synthesis", t_s, ndc)
    err2 = back_calculate(a_inj, e2, TH)
    return t_s, ndc, dc, correct, err1, err2
# [end: solve]


def carbon11():
    """The same two mistakes for a C-11 synthesis (register A-018): activity
    needed at the start of the synthesis for a given activity at its end."""
    dc, t_s, a_eos = data.reg("ch01_teaching.we7_c11")
    th = data.half_life("C-11", "min")
    ndc = model.to_non_decay_corrected(dc, t_s, th)
    k = dc / ndc
    return dc, t_s, a_eos, th, k, ndc, a_eos / ndc, a_eos / dc, a_eos * k / ndc


def main():
    t_s, ndc, dc, correct, err1, err2 = solve()
    r = Report()
    r.kv("synthesis time", t_s, ".0f", "min")
    r.kv("non-decay-corrected yield", ndc, ".3f")
    r.kv("decay-corrected yield", dc, ".3f")
    r.kv("ratio dc / ndc = exp(lambda t_s)", dc / ndc, ".4f")
    r.line()
    tab = [["correct (dc yield in stage model)", correct, 0.0],
           ["error 1: dc taken as practical", err1, 100 * (err1 / correct - 1)],
           ["error 2: ndc in stage model", err2, 100 * (err2 / correct - 1)]]
    r.table(["case", "A_EOB MBq", "error %"], tab, ["s", ".0f", "+.1f"])
    r.line()
    dc, t_s, a_eos, th, k, ndc, ok, e1, e2 = carbon11()
    r.line(f"C-11 (T1/2 {th:.2f} min), {t_s:.0f} min synthesis, "
           f"decay-corrected yield {dc:g},")
    r.line(f"{a_eos:g} GBq wanted at the end of synthesis")
    r.kv("lambda t_s", math.log(k), ".3f")
    r.kv("exp(lambda t_s)", k, ".3f")
    r.kv("practical yield", ndc, ".3f")
    r.table(["case", "A at start GBq", "error %"],
            [["correct", ok, 0.0], ["error 1: dc taken as practical", e1, 100 * (e1 / ok - 1)],
             ["error 2: decay counted twice", e2, 100 * (e2 / ok - 1)]],
            ["s", ".2f", "+.0f"])
    r.save("companion/ch01/expected/we7_yield.txt")


if __name__ == "__main__":
    main()
