"""Generated fragments for four tables of the early lessons (D-013):
tbl-ch31-times, tbl-ch31-currie, tbl-ch31-axial-ell, tbl-ch31-radial-d.
Reads the same scenario and silicon constants as the lesson programs.
Output: expected/l_gen_old.txt and chapters/31/_31-gen-{times,currie,
axial-ell,radial-d}.qmd
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

import common as c
from common import Report, data, m
import l_c_relative as rel
import l_d_doping as d
from l_h_extra import frag


def times(rep):
    r, pos, a, n_per_ug, rate = rel.scenario()
    lam = a["lam"]
    th = math.log(2) / lam
    rep.line("Mn-56: lambda %.4e /s, half-life %.0f s" % (lam, th))
    rows = []
    for ti, tc in ((60.0, 60.0), (300.0, 600.0), (1800.0, 3600.0),
                   (th, th), (3 * th, None)):
        f = m.sdc(lam, ti, 0.0, tc if tc else 1.0)
        rows.append([ti, f["S"], f["S"] / ti, tc if tc else "-",
                     f["C"] if tc else "-"])
    for r_ in rows:
        rep.line("%9.0f  %.5f  %.3e  %s  %s" % (
            r_[0], r_[1], r_[2], r_[3] if r_[3] == "-" else "%.0f" % r_[3],
            r_[4] if r_[4] == "-" else "%.4f" % r_[4]))
    out = []
    for ti, s_, sr, tc, cc in rows:
        out.append([ti, s_, sr,
                    "" if tc == "-" else format(tc, ".0f"),
                    "" if cc == "-" else format(cc, ".4f")])
    frag("times", ["$t_i$ (s)", "$S$", r"$S/t_i$ ($\mathrm{s^{-1}}$)", "$t_c$ (s)", "$C$"],
         out, [".0f", ".5f", ".3e", "s", "s"],
         r"ضریب اشباع و ضریب شمارش برای منگنز ۵۶. دو سطر آخر تابش یک و سه نیمه‌عمرند؛ $S/t_i$ سهم هر "
         r"ثانیه تابش است. نتیجه آموزشی — مقدار طراحی نیست.",
         "tbl-ch31-times")


def currie(rep):
    r = rel.scenario()[0]
    k, rho = 1.645, r["currie_rho"]
    base = r["currie_background_counts"]
    rows = []
    for b in (base / 4, base, base * 4):
        lc = k * math.sqrt(b * (1 + rho))
        ld = 2 * lc + k * k
        rows.append([b, lc, ld, ld / b])
    rep.line("Currie, k %.3f, rho %.2f, base B %g" % (k, rho, base))
    for r_ in rows:
        rep.line("B %7.0f  Lc %.2f  Ld %.2f  Ld/B %.3f" % tuple(r_))
    frag("currie", ["زمینه $B$ (شمارش)", "$L_C$", "$L_D$", "$L_D/B$"], rows,
         [".0f", ".1f", ".1f", ".2f"],
         "حد تصمیم و حد آشکارسازی، به شمارش، برای سه زمینه. نتیجه آموزشی — مقدار طراحی نیست.",
         "tbl-ch31-currie")


def axial(rep, h_e):
    rows = []
    for ell in (10.0, 15.0, 20.0, 30.0, 40.0):
        end = math.cos(math.pi * (ell / 2) / h_e)
        rows.append([ell, end, (1 - end) * 100])
        rep.line("ell %4.0f  ratio %.4f  loss %.2f" % (ell, end, (1 - end) * 100))
    frag("axial-ell", [r"$\ell$ (cm)", "نسبت شار انتها به شار وسط", "افت (٪)"], rows,
         [".0f", ".4f", ".2f"],
         "شار در دو انتهای شمش برای پنج طول، با نیمرخ کسینوسی فرضی به ارتفاع $%.0f$ سانتی‌متر؛ پایه: شار "
         "وسط شمش. نتیجه آموزشی — مقدار طراحی نیست." % h_e, "tbl-ch31-axial-ell")


def radial(rep, l_dif):
    rows = []
    for rr in (0.99, 0.97, 0.95, 0.90):
        x = brentq(lambda v: 1.0 / m.bessel_i0(v) - rr, 1e-6, 5.0)
        rows.append([rr, x, 2 * x * l_dif])
        rep.line("axis/surface %.2f  R/L %.3f  diameter %.1f cm" % (rr, x, 2 * x * l_dif))
    frag("radial-d", ["نسبت شار محور به شار سطح", "$R/L$", "قطر شمش (cm)"], rows,
         [".2f", ".3f", ".1f"],
         "قطری که شار محور شمش را به نسبت داده‌شده می‌رساند، با طول پخش $%.1f$ سانتی‌متر؛ پایه: شار سطح. "
         "حساب با پراکندگی سیلیکون پودری است؛ در تک‌بلور، قطر مجاز برای همان نسبت بزرگ‌تر است. "
         "نتیجه آموزشی — مقدار طراحی نیست." % l_dif, "tbl-ch31-radial-d")


def main():
    rep = Report()
    rep.line("Generated early-lesson tables (D-013)")
    times(rep)
    rep.line()
    currie(rep)
    rep.line()
    s = d.silicon()
    l_dif = d.si_diffusion(s)["l_dif"]
    h_e = (data.reg("hrr.active_height") / 10.0
           + 2 * data.reg("hrr.axial_reflector_savings_cm"))
    axial(rep, h_e)
    rep.line()
    radial(rep, l_dif)
    rep.save("companion/ch31/expected/l_gen_old.txt")


if __name__ == "__main__":
    main()
