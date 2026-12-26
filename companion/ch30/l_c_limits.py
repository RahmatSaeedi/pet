"""Lesson sec-ch30-c-limits: recombination (eq-ch30-collect), linearity from a
decaying source, background current and the lead sleeve (physics only).

    python companion/ch30/l_c_limits.py
"""
import math

import common as c
import lib_c as lc
import model as m
from common import Report, t30

SAVE = "companion/ch30/expected/l_c_limits.txt"
U_BKG_PA = 0.10   # teaching background-current uncertainty, pA (assumed here)


def main() -> None:
    rep = Report()
    a_s = t30("saturation")["a_s_GBq"]
    rep.line(f"Collection efficiency eta_col = 1/(1 + A/Z_rec), Z_rec = {a_s:.0f} GBq")
    rows = []
    for a in (0.37, 3.7, 37.0, 100.0, 370.0):
        f = m.collection_efficiency(a, a_s)
        rows.append([a, f, 1.0 - f, a / a_s])
    rep.table(["A/GBq", "eta_col", "loss", "A/Z_rec"], rows, [".2f", ".5f", ".5f", ".5f"])
    rep.line()
    lam = c.lam_s("F-18")
    t_half = math.log(2.0) / lam
    a0 = 100.0
    rep.line("Decaying F-18 source from 100 GBq: R(t)e^{lam t}/R(0)")
    rows = []
    for n in (0.0, 1.0, 2.0, 4.0, 8.0):
        t = n * t_half
        a = a0 * math.exp(-lam * t)
        ratio = m.collection_efficiency(a, a_s) / m.collection_efficiency(a0, a_s)
        small = 1.0 + a0 / a_s * (1.0 - math.exp(-lam * t))
        rows.append([n, a, ratio, small])
    rep.table(["t/T_half", "A/GBq", "ratio", "1+(A0/Zrec)(1-e)"], rows,
              [".0f", ".3f", ".5f", ".5f"])
    rep.line()
    k = lc.k_resp("F-18")
    rep.line(f"Background: u(I_bg) = {U_BKG_PA} pA assumed; K(F-18) = {k:.3f} pA/MBq")
    rows = []
    for a in (0.5, 1.0, 10.0, 100.0):
        rows.append([a, k * a, U_BKG_PA / (k * a) * 100.0])
    rep.table(["A/MBq", "I/pA", "u_bkg/I %"], rows, [".1f", ".1f", ".3f"])
    rep.line()
    rep.line("Lead sleeve, 6 mm (exp(-mu rho t))")
    rows = []
    for e in (140.511, 181.068, 739.5, 777.921):
        rows.append([e, m.mu_pb(e), m.lead_transmission(e, 6.0)])
    rep.table(["E/keV", "mu/rho", "T(6 mm)"], rows, [".3f", ".4f", ".3e"])
    rep.line()
    rows = [[t, m.lead_transmission(140.511, t), m.lead_transmission(739.5, t)]
            for t in (0.0, 2.0, 4.0, 6.0, 8.0)]
    rep.table(["t/mm", "T(140.5)", "T(739.5)"], rows, [".1f", ".3e", ".4f"])
    rep.line()
    k_tc, k_mo = lc.k_resp("Tc-99m"), lc.k_resp("Mo-99")
    kf_tc, kf_mo = lc.lead_filtered_k("Tc-99m", 6.0), lc.lead_filtered_k("Mo-99", 6.0)
    x = t30("mo99_eluate")["x_e"]
    rep.line(f"Eluate with A(Mo)/A(Tc) = {x:.1e} (teaching ratio)")
    rep.kv("K Tc-99m, no sleeve", k_tc, ".4f", "pA/MBq")
    rep.kv("K Mo-99, no sleeve", k_mo, ".4f", "pA/MBq")
    rep.kv("K Tc-99m, 6 mm Pb", kf_tc, ".4e", "pA/MBq")
    rep.kv("K Mo-99, 6 mm Pb", kf_mo, ".4f", "pA/MBq")
    rep.kv("Mo share of current, no sleeve", x * k_mo / (k_tc + x * k_mo), ".3e")
    rep.kv("Mo share of current, 6 mm Pb", x * kf_mo / (kf_tc + x * kf_mo), ".5f")
    rep.kv("ratio at which shares are equal", kf_tc / kf_mo, ".3e")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
