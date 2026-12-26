"""Lesson sec-ch36-f-selflimit: self-limiting behaviour. The benchmark 1.50 $
ramp in 0.5 s from 1 W with NO shutdown, with the feedback coefficients
multiplied by 0, 0.5, 1 and 1.5. Chapter 13's simulate (which calls
Chapter 12's reference matrix); absolute numbers belong to ANL (register),
this program prints only ratios and the model's own changes.
Output: expected/l_f_selflimit.txt"""
import numpy as np
import common as c
from common import Report, data, m


# [start: solve]
def run(scale, rd=1.5, t_end=0.8):
    c13, m13 = c.ch13_common(), c.ch13_model()
    D = c.beta_eff()
    T = float(data.reg("hrr_kin12.tr_fast_ramp_time"))
    P0 = float(data.reg("hrr_kin12.tr_initial_power"))
    opts = c13.solver_opts()
    opts["max_step"] = 1.0e-3
    k, th = c13.kin(), c13.thermal()
    fb = c13.feedback(scale, scale)
    res = m13.simulate(k, th, fb, P0, t_end,
                       rho_ext=m13.ramp(rd * D / T, rho_max=rd * D), **opts)
    i = int(res.P.argmax())
    return dict(res=res, Ppk=res.P[i], tpk=res.t[i], Epk=res.E[i],
                Pend=res.P[-1], net=(res.rho_ext[i] + res.rho_fb[i]) / D,
                Tf=res.Tf.max())
# [end: solve]


def main():
    sl = data.reg("hrr_safety13.anl_selflimited_leu")
    r = Report()
    scales = c.a36("protected_ramp")["feedback_scales"]
    out = {s: run(s) for s in scales}
    rows = []
    for s in scales:
        o = out[s]
        rows.append([s, o["Ppk"] / 1e6, o["tpk"], o["Epk"] / 1e6, o["net"],
                     o["Tf"]])
    r.table(["scale", "peak MW", "t peak s", "E peak MJ", "net $", "Tf max C"],
            rows, [".1f", ".4g", ".3f", ".3g", ".3f", ".1f"])
    r.line()
    r.kv("ANL self-limited peak (register)", sl["p_peak_MW"], ".0f", "MW")
    r.kv("model / ANL peak, scale 1 (base: ANL)",
         out[1.0]["Ppk"] / 1e6 / sl["p_peak_MW"], ".3f")
    r.kv("model / ANL energy, scale 1 (base: ANL)",
         out[1.0]["Epk"] / 1e6 / sl["e_peak_MJ"], ".3f")
    r.kv("peak(0.5) / peak(1.0)", out[0.5]["Ppk"] / out[1.0]["Ppk"], ".3f")
    r.kv("peak(1.5) / peak(1.0)", out[1.5]["Ppk"] / out[1.0]["Ppk"], ".3f")
    r.save(c.out("l_f_selflimit"))


if __name__ == "__main__":
    main()
