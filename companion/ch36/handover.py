"""Chapter 36 hand-over (D-929/D-936 schema): every key carries
{value, unit, note, tag, source, retrieved}. Tags are AUTHORED per value.
Every published key is a result of this book's own arithmetic, so the tag
is m; each note names the tag of every input. The chapter's assumptions are
in the register (group ch36, A-713 ...). Key NAMES identify an object or a
basis, never a magnitude. Writes expected/handover.json, handover.txt and
chapters/36/_36-gen-handover.qmd."""
from __future__ import annotations

import json
import os
import re

import numpy as np
import common as c
from common import data, m, Report, ROOT, RETRIEVED
import l_c_hazard as hz
import l_d_graded as lg
import l_d_index as li
import l_e_did as ldid
import l_e_dec as ld
import l_f_single as lst
import l_f_selflimit as lsl
import l_g_margin as lgm
import l_h_surveil as lsv

JSON = os.path.join(ROOT, "companion", "ch36", "expected", "handover.json")
NL = chr(10)


# [start: build]
def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source="Chapter 36 model"):
        assert note and source and RETRIEVED and tag in ("a", "b", "c", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": tag, "source": source, "retrieved": RETRIEVED}

    lad = lg.ladder()
    ref = data.reg("ch36.reference_power_reactor")["thermal_MW"]
    put("graded.power_ratio.reference_over_hrr",
        lad["ref"]["P"] / lad["HRR"]["P"], "-",
        f"reference power {ref:.0f} MW (c, A-713) over the benchmark 10 MW "
        "(b); the same-fuel same-cycle-length assumption is part of the "
        "meaning")
    put("graded.i131_inventory.hrr", lad["HRR"]["A_I"], "Bq",
        "saturation form F y (1 - exp(-lam T)): fission rate from Chapter 32 "
        "(m), I-131 cumulative yield from Chapter 27 (a, read from the "
        "evaluated file), half-life from "
        "the nuclear data (a), cycle length from Chapter 22 (m); no "
        "precursor delay, no burn-out")
    d = li.compare()
    put("graded.source_ratio.hrr_i131_over_cyclotron_yardstick",
        d["K_I"] / d["K_cyc"], "-",
        "unshielded air-kerma yardstick of the core I-131 over the Chapter "
        "32 hot-cell yardstick (m); a source ranking, not a risk ranking")
    th, Tf, Tc, Ef, Ec = hz.stored()
    w = c.ch22()
    put("hazard.stored_energy.seconds_of_full_power",
        m.seconds_of_power(Ef + Ec, c.P_NOM), "s",
        "fuel and coolant sensible energy above the inlet from the Chapter "
        "13 lumped model (m) divided by the benchmark power (b)")
    put("hazard.decay_energy_first_minute.over_stored",
        w.energy(60.0) / (Ef + Ec), "-",
        "Chapter 22 decay energy of the first 60 s (m) over the stored "
        "energy of the same Chapter 13 lumped model (m)")
    k1 = hz.bare_element(1.0)
    cov = re.search(r"coverage by line data ([0-9.]+)",
                    c.hand(32)["spent.photon_power_per_element.cooling_1_d"]
                    ["note"]).group(1)
    put("hazard.bare_element.air_kerma_rate_1m_1d", k1, "Gy/h",
        "point-source air kerma of one spent element at one day of cooling, "
        "no shield, no self-absorption in the element (that makes it HIGH): "
        "the sum over photon lines published by Chapter 32 (m); line data "
        f"cover {cov} of the photon power and U-239, Np-239 are left out "
        "(that makes it LOW); before 2026-12-24 this key used the mean "
        "photon energy and was 14 % higher")
    names, f, full, without = ldid.barrier_chain()
    put("did.barrier_chain.escape_fraction", full, "-",
        "product of four escape fractions (c, A-702), independent barriers "
        "assumed")
    p_l = data.reg("ch36.organisational_factor")
    put("did.levels.failure_with_shared_cause_largest_beta",
        m.levels_failure(p_l["p_levels"], p_l["beta_org"][-1], p_l["p_org"]),
        "-", "four level failure probabilities (c, A-707); a shared cause is "
        "present with probability 0.2 (the largest of the list, c, A-707); "
        "that number is the probability of a cause, not a beta factor")
    all4, rows = lst.stuck_rod()
    wst = max(rows, key=lambda t: -t[1])
    put("single_failure.three_rods_left.largest_rod_fails", -wst[2], "$",
        "exact three-rod worth after the most valuable rod fails: Chapter "
        "11 model tuned to the ANL four-rod worth (b); dollar uses "
        "beta_eff 0.007275 (b)")
    put("single_failure.subtraction_excess.largest_rod_fails",
        wst[3] / wst[2] - 1.0, "-",
        "subtraction result over the exact three-rod result, base: the "
        "exact three-rod worth (m, same Chapter 11 model)")
    a = data.reg("ch36.reliability")
    put("redundancy.one_oo_two.largest_beta",
        m.one_oo_two_unavail(a["u1_per_demand"], a["beta_list"][-1]), "-",
        f"train unavailability {a['u1_per_demand']:.0e} and the largest beta "
        f"{a['beta_list'][-1]} (both c, A-705); Chapter 5's beta-factor form")
    put("redundancy.two_oo_three.largest_beta",
        m.two_oo_three_unavail(a["u1_per_demand"], a["beta_list"][-1]), "-",
        f"same inputs as the 1oo2 key (u1 {a['u1_per_demand']:.0e}, beta "
        f"{a['beta_list'][-1]}, c, A-705), 2-of-3 logic")
    dd, M, Eh, Et, zb, t1 = ld.grace()
    put("grace.time_to_boiling_adiabatic", t1 / 86400.0, "d",
        "time to reach boiling, not a grace period: no safety function ends "
        "at 100 C; adiabatic: Chapter 22 decay energy after ONE cycle (m) against the "
        "energy to heat the register pool from 38 to 100 C (c); no leak; NOT "
        "a bound: heat losses would lengthen it, a longer core history and "
        "spent fuel in the pool shorten it (next keys)")
    put("grace.time_to_boiling_adiabatic.equilibrium_core",
        ld.time_for_energy(Eh, "eq", False) / 86400.0, "d",
        "same balance; tenths of the core have seen 1 to 10 cycles "
        "(Chapter 22 history, m)")
    put("grace.time_to_boiling_adiabatic.equilibrium_core_and_rack",
        ld.time_for_energy(Eh, "eq", True) / 86400.0, "d",
        "same balance, equilibrium core plus Chapter 22's full rack of spent "
        "elements at constant heat (m); no leak, no loss, rods in")
    put("grace.pool_heat_capacity.seconds_of_full_power", Eh / c.P_NOM, "s",
        "energy to heat the register pool from 38 to 100 C (c) over the "
        "benchmark power (b)")
    put("grace.boiloff_depth_from_leftover_energy", zb, "m",
        "decay energy remaining after heating to 100 C divided by "
        "rho A h_fg at 100 C (Chapter 22 saturation table, a); pool area "
        "from the register (c)")
    sl = data.reg("hrr_safety13.anl_selflimited_leu")
    run1 = lsl.run(1.0)
    put("selflimit.peak_power.model", run1["Ppk"] / 1e6, "MW",
        "1.50 dollar ramp over 0.5 s from 1 W, no scram: Chapter 13 "
        "simulate with the Chapter 12 matrix (m), ANL feedback coefficients "
        "(b)")
    put("selflimit.peak_over_anl", run1["Ppk"] / 1e6 / sl["p_peak_MW"], "-",
        "model peak over the ANL published peak 283 MW (b), base: ANL")
    # The protected-ramp peak power is OWNED by Chapter 37
    # (ria.fast_1p50.peak_MW); Chapter 36 reads it, never publishes it (D-982).
    mod, anl = lgm.margins()[2], lgm.margins()[1]
    put("margin.onb_model_over_anl", mod[0] / anl[0], "-",
        "Chapter 21 model with ANL factors (m) over the published ANL "
        "margin (b), base: ANL")
    lam, rws = lsv.table()
    put("surveillance.unavailability_exact.longest_interval", rws[-1][2],
        "-", f"exact mean over the interval: undetected failure rate "
        f"{lam:.0e} per h and interval {rws[-1][0]:.0f} h, both from the "
        "register (c, A-705)")
    return out
# [end: build]


def main():
    h = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("Chapter 36 hand-over: every key tag m; source and date in JSON")
    for k, v in h.items():
        r.line(f"{k[:70]}")
        r.line(f"   {v['value']:.5g} {v['unit']} ({v['tag']})")
    r.save("companion/ch36/expected/handover.txt")
    fa = {
        "graded.power_ratio.reference_over_hrr": "نسبت توان رآکتور قدرت به همایون",
        "graded.i131_inventory.hrr": "ید ۱۳۱ در قلب، پایان چرخه",
        "graded.source_ratio.hrr_i131_over_cyclotron_yardstick": "نسبت شاخص بی‌حفاظ ید ۱۳۱ قلب به شاخص سلول داغ",
        "hazard.stored_energy.seconds_of_full_power": "انرژی گرمایی ذخیره‌شده در قلب، بر توان اسمی",
        "hazard.decay_energy_first_minute.over_stored": "گرمای واپاشی دقیقه اول به گرمای ذخیره‌شده",
        "hazard.bare_element.air_kerma_rate_1m_1d": "کرمای هوا در یک متری مجموعه سوخت بی‌حفاظ، پس از یک روز",
        "did.barrier_chain.escape_fraction": "کسر گریخته از چهار سد",
        "did.levels.failure_with_shared_cause_largest_beta": "احتمال خرابی هر چهار سطح، وقتی علت مشترک با احتمال $0.2$ وجود دارد",
        "single_failure.three_rods_left.largest_rod_fails": "ارزش سه میله باقی‌مانده",
        "single_failure.subtraction_excess.largest_rod_fails": "خطای تفریق ارزش‌ها",
        "redundancy.one_oo_two.largest_beta": r"عدم دسترس‌پذیری یک از دو، با $u=0.01$ و $\beta=0.2$",
        "redundancy.two_oo_three.largest_beta": r"عدم دسترس‌پذیری دو از سه، با $u=0.01$ و $\beta=0.2$",
        "grace.time_to_boiling_adiabatic": "زمان رسیدن استخر از $38$ به $100$ درجه، بدون اتلاف گرما: قلب یک‌چرخه‌ای",
        "grace.time_to_boiling_adiabatic.equilibrium_core": "همان، قلب تعادلی",
        "grace.time_to_boiling_adiabatic.equilibrium_core_and_rack": "همان، قلب تعادلی و قفسه پر",
        "grace.pool_heat_capacity.seconds_of_full_power": "ظرفیت گرمایی استخر بر توان اسمی",
        "grace.boiloff_depth_from_leftover_energy": "پایین آمدن تراز آب، اگر همه گرمای واپاشی پس از رسیدن به $100$ درجه تا $10^8$ ثانیه (حدود سه سال) صرف تبخیر شود: قلب یک‌چرخه‌ای",
        "selflimit.peak_power.model": "قله توان گذرای ۱٫۵ دلاری بی‌خاموشی",
        "selflimit.peak_over_anl": "همان بر مقدار منتشرشده",
        "margin.onb_model_over_anl": "حاشیه آغاز جوشش، مدل بر مقدار منتشرشده",
        "surveillance.unavailability_exact.longest_interval": "عدم دسترس‌پذیری میانگین، آزمون سالانه",
    }
    assert set(fa) == set(h)
    unit = {"-": "بی‌یکا", "Bq": r"$\mathrm{Bq}$", "s": "ثانیه", "d": "روز",
            "$": "دلار", "m": "متر", "MW": r"$\mathrm{MW}$",
            "Gy/h": r"$\mathrm{Gy/h}$"}

    def num(x):
        t = f"{x:.4g}"
        if "e" in t or abs(x) >= 1e5:
            a, b = f"{x:.3e}".split("e")
            return "$" + a + r"\times10^{" + str(int(b)) + "}$"
        return f"${t}$"
    rows = ["| چه عددی | مقدار | یکا | نام کلید |", "|:------|--:|:--|:-------|"]
    zw = chr(0x200b)
    for k, v in h.items():
        kk = k.replace(".", "." + zw).replace("_", "_" + zw)
        rows.append(f"| {fa[k]} | {num(v['value'])} | {unit[v['unit']]} | [{kk}]{{.ltr}} |")
    cap = ("جدول تحویل فصل: عددهایی که فصل‌های دیگر می‌خوانند؛ همه (م). شرط هر "
           "عدد در یادداشت همان کلید آمده است {#tbl-ch36-handover}")
    txt = ("<!-- GENERATED by companion/ch36/handover.py; do not edit. -->"
           + NL + NL + NL.join(rows) + NL + NL + ": " + cap + NL)
    with open(os.path.join(ROOT, "chapters", "36", "_36-gen-handover.qmd"),
              "w", encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
