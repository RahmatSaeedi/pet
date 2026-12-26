"""WE 1-8 (A): calibrated activity on a label, syringe residual and the
activity actually administered (eq-ch01-calibrated, eq-ch01-residual).

Given values (teaching values, tag c, specific to this example):
  label: A_cal at t_cal; syringe measured before injection at t_meas;
  injected at t_inj; residual measured at t_res.
"""
from __future__ import annotations

import inputs
from inputs import T_HALF_F18 as TH
from homayoun.decay import decay, correct_to
from homayoun.report import Report

from inputs import data  # noqa: E402

# label MBq, label time, injection time, residual MBq, residual reading time,
# wanted MBq at injection (register A-018)
A_CAL, T_CAL, T_INJ, A_RES, T_RES, TARGET = data.reg("ch01_teaching.we8_label")


# [start: solve]
def solve():
    t_cal, t_inj, t_res = (inputs.hhmm(x) for x in (T_CAL, T_INJ, T_RES))
    a_syr = decay(A_CAL, t_inj - t_cal, TH)            # syringe at injection
    a_res_inj = correct_to(A_RES, t_res - t_inj, TH)   # residual at injection
    a_inj = a_syr - a_res_inj
    f_res = a_res_inj / a_syr
    # label activity that would have delivered TARGET at t_inj with this f_res
    a_cal_needed = correct_to(TARGET / (1 - f_res), t_inj - t_cal, TH)
    return a_syr, a_res_inj, a_inj, f_res, a_cal_needed
# [end: solve]


def main():
    a_syr, a_res, a_inj, f_res, a_need = solve()
    r = Report()
    r.line(f"Label: {A_CAL:.0f} MBq at {T_CAL}; injected at {T_INJ}; residual "
           f"{A_RES:.0f} MBq read at {T_RES}")
    r.line()
    r.kv("syringe activity at injection", a_syr, ".1f", "MBq")
    r.kv("residual, corrected to injection", a_res, ".1f", "MBq")
    r.kv("administered activity A_inj", a_inj, ".1f", "MBq")
    r.kv("residual fraction f_res", 100 * f_res, ".1f", "%")
    r.kv("A_inj / label value", a_inj / A_CAL, ".3f")
    r.kv("lost to the delay label -> injection", 100 * (1 - a_syr / A_CAL), ".1f", "%")
    r.kv("label value above A_inj by", 100 * (A_CAL / a_inj - 1), ".1f", "%")
    r.line()
    r.kv(f"label needed for {TARGET:.0f} MBq at {T_INJ}", a_need, ".1f", "MBq")
    r.save("companion/ch01/expected/we8_calibration.txt")


if __name__ == "__main__":
    main()
