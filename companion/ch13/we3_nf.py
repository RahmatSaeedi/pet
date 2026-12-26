"""WE 13-3 (A): Nordheim-Fuchs excursion of the HRR (illustrative).

Prompt-supercritical steps (A-244) from 1 W, adiabatic heating, linear
energy feedback rho = rho0 - gamma E. Two bounds on gamma:
  fuel only, Doppler only:     gamma_D = |alpha_f| / C_f
  fuel and water mixed, both:  gamma_M = |alpha_f + alpha_c| / (C_f + C_c)
Closed forms E_tot = 2 a0 Lambda/gamma, P_max = a0^2 Lambda/(2 gamma),
FWHM = 4 acosh(sqrt 2)/a0, a0 = (rho0 - beta)/Lambda; checked against the
numerical adiabatic burst (prompt only, and with the six families).
"""
from __future__ import annotations

import numpy as np

from common import data, dollar, feedback, kin, model, thermal
from homayoun.report import Report, write_csv


def gammas():
    th, fb = thermal(), feedback()
    gD = abs(fb.af) / th.Cf
    gM = abs(fb.af + fb.ac) / (th.Cf + th.Cc)
    return gD, gM, th, fb


# [start: solve]
def solve():
    k = kin()
    gD, gM, th, fb = gammas()
    cases = data.reg("ch13.nf_cases")
    P0 = float(cases["P0_W"])
    rows = []
    for rd in cases["steps_dollar"]:
        a0 = (rd - 1.0) * k.beta / k.Lam
        nD = model.nordheim_fuchs(a0, k.Lam, gD)
        nM = model.nordheim_fuchs(a0, k.Lam, gM)
        rows.append((rd, a0, nD, nM))
    checks = []
    for rd in (1.5, 2.0):
        rho0 = rd * k.beta
        a0 = (rho0 - k.beta) / k.Lam
        nf = model.nordheim_fuchs(a0, k.Lam, gD)
        t_end = 3.0 * np.log(nf["P_max"] / P0) / a0
        pr = model.adiabatic_burst(k, rho0, gD, P0, t_end, delayed=False)
        dl = model.adiabatic_burst(k, rho0, gD, P0, t_end, delayed=True)
        checks.append((rd, nf, pr, dl))
    return k, gD, gM, th, fb, rows, checks
# [end: solve]


def main():
    k, gD, gM, th, fb, rows, checks = solve()
    rep = Report()
    rep.line("Energy feedback coefficients (adiabatic)")
    rep.kv("C_f (meat + clad)", th.Cf / 1e3, ".2f", "kJ/K")
    rep.kv("C_f + C_c", (th.Cf + th.Cc) / 1e3, ".2f", "kJ/K")
    rep.kv("gamma_D = |a_f|/C_f", gD, ".4e", "1/J")
    rep.kv("gamma_M = |a_f + a_c|/(C_f + C_c)", gM, ".4e", "1/J")
    rep.line()
    rep.line("Closed forms; D: Doppler, fuel only; M: fuel and water mixed")
    rep.table(["step $", "a0 1/s", "FWHM ms", "E_tot D MJ", "P_max D MW",
               "E_tot M MJ", "P_max M MW"],
              [[rd, a0, nD["fwhm"] * 1e3, nD["E_tot"] / 1e6,
                nD["P_max"] / 1e6, nM["E_tot"] / 1e6, nM["P_max"] / 1e6]
               for rd, a0, nD, nM in rows],
              [".2f", ".2f", ".2f", ".3f", ".1f", ".3f", ".1f"])
    rep.line()
    rep.line("Numerical adiabatic burst from 1 W with gamma_D")
    rep.table(["step $", "model", "P_max MW", "E at peak MJ", "E end MJ",
               "FWHM ms"],
              _check_rows(checks), [".2f", "", ".2f", ".3f", ".3f", ".2f"])
    rep.save("companion/ch13/expected/we3_nf.txt")
    rd, nf, pr, dl = checks[0]
    tm, Pm = pr.peak()
    tt = np.linspace(tm - 0.08, tm + 0.08, 161)
    a0 = (rd - 1.0) * k.beta / k.Lam
    write_csv("diagrams/data/ch13-nf.csv", ["t", "p", "nf", "e", "rho"],
              [[(t - tm) * 1e3, float(np.interp(t, pr.t, pr.P)) / 1e6,
                float(model.nf_shape(t, a0, nf["P_max"], tm)) / 1e6,
                float(np.interp(t, pr.t, pr.E)) / 1e6,
                rd - gD * float(np.interp(t, pr.t, pr.E)) / k.beta]
               for t in tt])


def _fwhm(r):
    tm, Pm = r.peak()
    above = r.t[r.P >= Pm / 2]
    return above.max() - above.min()


def _check_rows(checks):
    out = []
    for rd, nf, pr, dl in checks:
        out.append([rd, "closed form", nf["P_max"] / 1e6, nf["E_peak"] / 1e6,
                    nf["E_tot"] / 1e6, nf["fwhm"] * 1e3])
        for name, r in (("prompt only", pr), ("six families", dl)):
            i = int(np.argmax(r.P))
            out.append([rd, name, r.P[i] / 1e6, r.E[i] / 1e6, r.E[-1] / 1e6,
                        _fwhm(r) * 1e3])
    return out


if __name__ == "__main__":
    main()
