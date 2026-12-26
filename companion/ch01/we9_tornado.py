"""WE 1-9 (A/E): tornado - which input of the WE 1-3 chain moves A_EOB most.

Each input is set to a low and a high value (finite changes, not
derivatives: sec-ch01-k-sensitivity), the others stay central. Ranges are
teaching values (tag c); the synthesis-time range is the IAEA RRS No. 3
statement "25-45 minutes".
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import Stage, back_calculate
from homayoun.report import Report, write_csv

# input -> (low, high); central values come from the register via we3_eob
_R = data.reg("ch01_teaching.tornado_ranges")          # A-019
RANGES = {
    "synthesis yield (ndc)": tuple(_R["yield_ndc"]),
    "synthesis time, min": tuple(_R["synthesis_min"]),
    "QC time, min": tuple(_R["qc_min"]),
    "transport, min": tuple(_R["transport_min"]),
    "wait at hospital, min": tuple(_R["wait_min"]),
    "transfer efficiency": tuple(_R["transfer_eff"]),
    "syringe efficiency": tuple(_R["syringe_eff"]),
    "administered, MBq": tuple(_R["admin_MBq"]),
}


def chain(p):
    """A_EOB (MBq) for a dict of inputs; the WE 1-3 chain."""
    eta_dc = model.to_decay_corrected(p["synthesis yield (ndc)"],
                                      p["synthesis time, min"], TH)
    st = [Stage("transfer", data.reg("fdg.transfer_min"), p["transfer efficiency"]),
          Stage("synthesis", p["synthesis time, min"], eta_dc),
          Stage("dispense+QC", p["QC time, min"], data.reg("fdg.qc_eff")),
          Stage("pack+dispatch", data.reg("fdg.dispatch_min")),
          Stage("transport", p["transport, min"]),
          Stage("wait", p["wait at hospital, min"]),
          Stage("syringe", 0.0, p["syringe efficiency"])]
    return back_calculate(p["administered, MBq"], st, TH)


def central():
    return {"synthesis yield (ndc)": data.reg("fdg.synthesis_yield_ndc"),
            "synthesis time, min": data.reg("fdg.synthesis_min"),
            "QC time, min": data.reg("fdg.qc_min"),
            "transport, min": data.reg("hospitals.h_b")[1],
            "wait at hospital, min": float(data.reg("ch01_teaching.we3_wait_min")),
            "transfer efficiency": data.reg("fdg.transfer_eff"),
            "syringe efficiency": data.reg("fdg.syringe_eff"),
            "administered, MBq": data.reg("fdg.admin_activity_MBq")}


# [start: solve]
def solve():
    c = central()
    base = chain(c)
    rows = []
    for name, (lo, hi) in RANGES.items():
        a_lo = chain({**c, name: lo})
        a_hi = chain({**c, name: hi})
        rows.append((name, lo, hi, a_lo, a_hi, abs(a_hi - a_lo)))
    rows.sort(key=lambda x: -x[5])
    eq_min = model.equivalent_minutes(c["synthesis yield (ndc)"], TH)
    return base, rows, eq_min
# [end: solve]


def main():
    base, rows, eq_min = solve()
    r = Report()
    r.kv("central A_EOB (WE 1-3)", base, ".0f", "MBq")
    r.line()
    tab = [[n, lo, hi, a_lo, a_hi, 100 * sw / base] for n, lo, hi, a_lo, a_hi, sw in rows]
    r.table(["input", "low", "high", "A_EOB lo", "A_EOB hi", "swing %"], tab,
            ["s", "g", "g", ".0f", ".0f", ".1f"])
    r.line()
    r.kv("1 point of ndc yield equals", eq_min, ".2f", "min of delay")
    lam = math.log(2) / TH
    r.kv("each minute of delay adds", 100 * (math.exp(lam) - 1), ".3f", "% to A_EOB")
    r.save("companion/ch01/expected/we9_tornado.txt")
    write_csv("diagrams/data/ch01-tornado.csv", ["rank", "lo", "hi"],
              [[k + 1, 100 * (x[3] / base - 1), 100 * (x[4] / base - 1)]
               for k, x in enumerate(rows)])


if __name__ == "__main__":
    main()
