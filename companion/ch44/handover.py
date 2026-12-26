"""Chapter 44 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929). The tag
is AUTHORED per value (D-932a): each value is this book's own arithmetic on
inputs of register group hf (A-860 ... A-876; tag c except stature and body
ratios, tag b), so it is `m`. The note's basis string is GENERATED from
the same variables that compute the value (D-929b) and names each input's tag.
Keys that read a value of another chapter name that chapter and its tag.

These are teaching results of teaching models. They are not facility values,
not limits, and not targets.
"""
from __future__ import annotations

import json
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch44", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC = "Chapter 44 teaching models (register hf)"


# [start: build]
def build() -> dict:
    V = json.load(open(os.path.join(ROOT, "companion", "ch44", "expected", "valid.json"), encoding="utf-8"))
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": RETRIEVED}

    L = c.R("link_table")
    put("link.cost_as_built", V["link_asbuilt"], "weight m",
        f"sum over pairs of link weight times distance for the as-built arrangement {L['as_built']} "
        "of six elements; weights from frequency and importance matrices (tag c, A-863)")
    put("link.cost_best", V["link_best"], "weight m",
        f"minimum of the same sum over all {720} arrangements of six elements on six slots (tag c, A-863); "
        "a comparison of layouts, not a design")
    put("anthro.stature_p5_mixed", V["anthro_p5_mix"] / 1000.0, "m",
        "fifth percentile of an equal mixture of two normal stature distributions (women and men, mean and sd tag b, equal shares tag c, A-864)")
    put("anthro.stature_p95_mixed", V["anthro_p95_mix"] / 1000.0, "m",
        "ninety-fifth percentile of the same mixture (mean and sd tag b, equal shares tag c, A-864)")
    put("anthro.joint_accommodation_rho08", V["joint_exact_rho08"], "1",
        "exact fraction inside the P5-P95 box on two body dimensions correlated at 0.8 (tag c, A-864 and A-865)")
    put("sight.required_eye_height", V["sight_e_req"], "m",
        "eye height needed to see the lowest display row over a console edge, by similar triangles; "
        "geometry (tag c, A-866)")
    put("alarm.wait_mm1_60_per_h", V["alarm_wq_th_60"], "s",
        "mean queue wait of an M/M/1 alarm queue at 60 per hour with 45 s service (tag c, A-867); "
        "a queue model, not a console specification")
    put("alarm.p_late_at_6_per_h", V["alarm_plate_6"], "1",
        "probability that the response misses a 30 min window at 6 alarms per hour, response lognormal "
        "median 5 min and sigma 0.7 (tag c, A-867); same formula as Chapter 38 hep_time. Shortcut: the mean wait is "
        "added to the median; adding the wait draw by draw gives "
        f"{V['late_sum_6']:.4f}")
    put("access.ramp_force_1_12", V["access_f12"], "N",
        "push force on a 1:12 ramp for a loaded cart, m g (sin(theta) + mu cos(theta)) (tag c, A-869); the 1:12 ratio is a teaching value, not a code requirement")
    put("decon.df8_stainless", V["decon_df8_stainless"], "1",
        "decontamination factor after 8 wiping cycles, two-pool model, stainless finish (tag c, A-870)")
    put("decon.df8_bare_concrete", V["decon_df8_bare"], "1",
        "same, bare concrete; most activity sits in the pore pool, where wiping is nearly ineffective (tag c, A-870)")
    put("decay.F18_df_12h", V["decay_F18_df12"], "1",
        "decay factor of F-18 after 12 h; the half-life is read from the nuclear data file (tag a), the 12 h is a teaching choice (tag c)")
    put("select.first_place_score", V["select_top"], "1",
        "highest weighted score among six finishes; the margin to second place is "
        f"{V['we3_gap']:.2f} (scores and weights tag c, A-871); a ranking is not a choice")
    put("route.plug_mass_t", V["plug_mass_t"], "t",
        "mass of a 1.2 x 1.2 m removable plug of Chapter 34 zone a thickness at NIST concrete density; "
        "thickness is Chapter 34 tag m (itself resting on a placeholder attenuation length, Chapter 34 U-333, so digits beyond the third carry no meaning), density NIST, section tag c, A-872")
    put("route.min_corridor_m", V["corridor_min"], "m",
        "smallest right-angle corridor width through which the yoke half (teaching size, A-872) and the plug "
        "both pass, with 0.10 m clearance on every side")
    put("lift.leg_tension_60deg_kN", V["lift_T60_kN"], "kN",
        "tension in one leg of a two-leg sling at 60 degrees from horizontal for the plug weight; geometry only (tag c, A-873)")
    put("route.dose_per_pass_2m_uGy", V["dose_pass_2m"], "uGy",
        "air kerma of one walking pass at 2 m offset past a 10 GBq F-18 point source at 1.2 m/s; "
        "constant from Chapter 32 gammaK.F-18 (tag m), activity and speed tag c, A-874")
    put("envelope.U_value", V["env_U"], "W/(m2 K)",
        "series sum of layer resistances of four layers and two surface films (tag c, A-875)")
    put("envelope.condensation_margin", V["env_margin"], "K",
        "inner surface temperature minus the stated dew point of 14 C (tag c, A-875)")
    put("life.carbonation_median_a", V["life_median"], "a",
        "median time for the carbonation front to reach the bar, (c/K)^2 with median cover and coefficient (tag c, A-876)")
    put("life.p_init_50a", V["life_p50_exact"], "1",
        "probability that the front has reached the bar by 50 a, lognormal exact (tag c, A-876)")
    return out
# [end: build]


FA = {
    "link.cost_as_built": ("هزینه پیوند، چیدمان نخست", "متر، وزن‌دار"),
    "link.cost_best": ("هزینه پیوند، بهترین چیدمان", "متر، وزن‌دار"),
    "anthro.stature_p5_mixed": ("صدک پنجم قد همه کاربران", "متر"),
    "anthro.stature_p95_mixed": ("صدک نودوپنجم قد همه کاربران", "متر"),
    "anthro.joint_accommodation_rho08": ("پوشش مشترک دو حد نود درصدی، همبستگی $0.8$", "بی‌یکا"),
    "sight.required_eye_height": ("ارتفاع چشم لازم برای دیدن ردیف پایین", "متر"),
    "alarm.wait_mm1_60_per_h": ("میانگین انتظار، شصت هشدار مستقل در ساعت", "ثانیه"),
    "alarm.p_late_at_6_per_h": ("احتمال جواب پس از سی دقیقه، شش هشدار در ساعت", "بی‌یکا"),
    "access.ramp_force_1_12": ("نیروی هل صد کیلوگرم، شیب یک به دوازده", "نیوتن"),
    "decon.df8_stainless": ("ضریب پاک‌سازی فولاد پس از هشت دور", "بی‌یکا"),
    "decon.df8_bare_concrete": ("ضریب پاک‌سازی بتن خام پس از هشت دور", "بی‌یکا"),
    "decay.F18_df_12h": ("نسبت فعالیت آغازی فلوئور-۱۸ به فعالیت پس از دوازده ساعت", "بی‌یکا"),
    "select.first_place_score": ("جمع وزنی گزینه اول پوشش", "بی‌یکا"),
    "route.plug_mass_t": ("جرم درپوش بتنی", "تن"),
    "route.min_corridor_m": ("کمترین پهنای راهرو برای درپوش و نیم‌یوغ", "متر"),
    "lift.leg_tension_60deg_kN": ("کشش هر طناب درپوش، $60$ درجه از افق", "کیلونیوتن"),
    "route.dose_per_pass_2m_uGy": ("کرمای هوای یک عبور از دو متری", "میکروگری"),
    "envelope.U_value": ("ضریب انتقال گرمای دیوار", "وات بر متر مربع کلوین"),
    "envelope.condensation_margin": ("دمای سطح داخلی منهای نقطه شبنم", "کلوین"),
    "life.carbonation_median_a": ("میانه زمان رسیدن جبهه به میلگرد", "سال"),
    "life.p_init_50a": ("احتمال رسیدن جبهه تا سال پنجاهم، یک نقطه", "بی‌یکا"),
}


def table(d: dict) -> None:
    nl, zw = chr(10), chr(0x200b)
    assert set(FA) == set(d), set(FA) ^ set(d)
    rows = ["| چه چیزی | مقدار | یکا | نام کلید |", "|:-------|---:|:----|:--------|"]
    for k, v in d.items():
        kk = k.replace(".", "." + zw).replace("_", "_" + zw)
        fa, unit = FA[k]
        rows.append(f"| {fa} | ${float(format(v['value'], '.5g'))!r}$ | {unit} | [{kk}]{{.ltr}} |")
    txt = ("<!-- GENERATED by companion/ch44/handover.py; do not edit. -->" + nl + nl + nl.join(rows) + nl + nl
           + ": مقدارهایی که فصل‌های بعد از این فصل می‌خوانند. همه محاسبه‌شده‌اند (م) و بر فرض‌های آموزشی تکیه دارند "
           + "{#tbl-ch44-handover}" + nl)
    path = os.path.join(ROOT, "chapters", "44", "_44-gen-handover.qmd")
    with open(path, "w", encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


def main():
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    table(d)
    lines = [f"{k:36s} {v['value']:.6e} {v['unit']}" for k, v in d.items()]
    with open(JSON.replace(".json", ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
