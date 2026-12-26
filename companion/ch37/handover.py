"""Chapter 37 hand-over: expected/handover.json (six fields per key, D-929)
and the generated table chapters/37/_37-gen-handover.qmd (D-013).

Every key is a computed teaching result: tag m (D-936), never a letter of
provenance. The note is built from the same variables that compute the value
(D-929b) and names each input's own tag. Nothing here is a limit, a setpoint
or a design value."""
from __future__ import annotations

import json
import math
import os
import re
from datetime import date

import numpy as np

import common as c
import scen as s
from homayoun import data

m = c.own
RET = date.today().isoformat()
D = c.dollar()
SRC = "Chapter 37 companion (companion/ch37), teaching model of Chapters 12/13/22"
K = {}


def put(key, value, unit, note, source=SRC):
    K[key] = dict(value=float(value), unit=unit, note=note, tag="m",
                  source=source, retrieved=RET)


sc = c.c13.bench_scram()
fbn = ("feedback (b) ANL alpha_doppler, alpha_water_temperature, "
       "alpha_water_density (hrr.*); kinetics (b) ANL LEU six groups; ")
for rd, lab in ((1.5, "fast_1p50"), (1.35, "fast_1p35")):
    r = s.ria(rd, 0.5, 1.2)
    i = int(r.P.argmax())
    base = (f"{rd} $ linearly in 0.5 s from {s.P0_RIA:g} W (b), shutdown "
            f"definition (b): 12 MW trip, {sc.delay * 1e3:g} ms delay, "
            f"{sc.worth / D:g} $ in {sc.duration:g} s; {fbn}book dollar "
            f"beta_eff = {D} (b); two-node core (c, Ch 13); no boiling (U-217)")
    put(f"ria.{lab}.peak_MW", r.P[i] / 1e6, "MW", f"peak power; {base}")
    put(f"ria.{lab}.t_peak_s", r.t[i], "s", f"time of the peak; {base}")
    put(f"ria.{lab}.trip_s", r.t_trip, "s", f"time the power reaches 12 MW; {base}")
r = s.ria(0.09 * 30.0, 30.0, 30.0, max_step=0.01, ramp_max=3.0 * D)
put("ria.slow_0p09.peak_MW", r.P.max() / 1e6, "MW",
    f"0.09 $/s ramp from {s.P0_RIA:g} W (b), same shutdown definition and "
    f"feedback as the fast ramps; {fbn}two-node core (c, Ch 13)")
for dl in (0.0125, 0.1):
    r = s.ria(1.5, 0.5, 1.2, delay=dl)
    put(f"ria.fast_1p50.peak_MW_delay_{int(dl * 1e4):04d}e-4s", r.P.max() / 1e6,
        "MW", f"1.50 $ in 0.5 s; shutdown delay changed to {dl * 1e3:g} ms "
        f"from the benchmark 25 ms (b); {fbn}two-node core (c, Ch 13)")
# loss of flow
for tau in (1.0, 25.0):
    x = s.lof(tau=tau)
    base = (f"exponential flow decay tau = {tau:g} s (b), start "
            f"{float(data.reg('hrr_safety13.lof_initial_power')) / 1e6:g} MW (b), "
            "trip at 85 % flow (b); Chapter 22 teaching model: equal-share "
            "551-channel core (U-210), no valve logic (U-216), no boiling or "
            "real hot channel (U-217)")
    put(f"lof.exp_{int(tau)}s.trip_s", x["trip"], "s", f"time of the trip; {base}")
    put(f"lof.exp_{int(tau)}s.hot_spot_first_peak_C", x["hc1"], "C",
        f"hot-spot clad estimate of Ch 13 (hot-channel factors (b) 1.4 x 1.2 x 1.5) on the first peak; {base}")
# the explicit hot channel (added 2026-12-24)
from l_hot import lof_case, ria_case  # noqa: E402

hcn = ("explicit hot channel (hot.py): factors 1.4 x 1.2 and axial 1.5 (b), "
       "Dittus-Boelter, McAdams boiling above saturation (b, secondary), no "
       "critical heat flux and no void feedback; ")
put("ria.fast_1p50.hot_channel_clad_peak_C", ria_case()[1]["clad"], "C",
    hcn + "1.50 $ in 0.5 s with the benchmark shutdown definition (b)")
for tau in (1.0, 25.0):
    put(f"lof.exp_{int(tau)}s.hot_channel_clad_peak_C", lof_case(tau)[1]["clad"],
        "C", hcn + f"flow decay tau = {tau:g} s (b) from 12 MW (b), first peak only")
x = s.lof(flywheel=True, P=c.P_NOM, t_end=3600.0, n2=8000, max_step=2.0)
put("lof.flywheel_10MW.reversal_s", x["rev"], "s",
    f"time the core flow passes zero; flywheel coastdown (c, A-422) tau = "
    f"{x['tau_h']:.2f} s, start {c.P_NOM / 1e6:g} MW (b); Chapter 22 teaching model")
put("lof.flywheel_10MW.second_peak_fuel_C", x["Tf2"], "C",
    "second fuel-node maximum after the reversal; same basis as the reversal key")
# loss of coolant
pp, br = data.reg("ch22.pool"), data.reg("ch37.breach")
A, H = float(pp["surface_m2"]), float(pp["depth_m"])
a = math.pi / 4 * float(br["diameter_m"]) ** 2
t_top = m.drain_time(A, a, H, float(br["core_top_m"]), float(br["Cd"]))
put("loca.drain_time_to_core_top_h", t_top / 3600, "h",
    f"Torricelli: A = {A:g} m2, H = {H:g} m (c, A-421), opening {float(br['diameter_m']) * 100:g} cm "
    f"at the floor, Cd {float(br['Cd'])} (c, A-723), core top {float(br['core_top_m'])} m; no siphon")
thp = c.c13.thermal_parts()
tt = np.geomspace(60.0, 3.0e6, 60)
rat = s.decay_ratio(tt)
Pu = float(np.interp(math.log(t_top), np.log(tt), rat)) * c.P_NOM
put("loca.dry_core_adiabatic_rate_K_s", Pu / thp["Cf"], "K/s",
    f"decay power at uncovery {Pu / 1e3:.1f} kW (Ch 22 summation, tag m) over "
    f"Cf = {thp['Cf'] / 1e3:.1f} kJ/K of fuel and clad (Ch 13 geometry, b); "
    "upper bound with no loss and no stored water: its looseness is stated in the lesson")
pool_Mcp = (float(pp["volume_m3"]) * c.c22.water(float(pp["T0_C"]), "rho")
            * c.c22.water(float(pp["T0_C"]), "cp"))
put("sink.pool_heating_rate_10MW_K_h", c.P_NOM / pool_Mcp * 3600, "K/h",
    f"all of {c.P_NOM / 1e6:g} MW (b) into {float(pp['volume_m3']):g} m3 (c, A-421) "
    f"of water at {float(pp['T0_C']):g} C; no loss, no shutdown")
# BEPU and Wilks
with open(c.out("l_bepu").replace("companion/ch37/", c.HERE + "/"),
          encoding="utf-8") as fh:
    txt = fh.read()


def grab(label):
    mm = re.search(re.escape(label) + r"[ .]*([0-9.]+)", txt)
    return float(mm.group(1))


put("bepu.sample_p95_MW", grab("sample 95th percentile"), "MW",
    "95th percentile of the peak over the sampled runs (A-725 independent "
    "uniform inputs, tag c; n and standard error are printed in the lesson output)")
put("bepu.conservative_peak_MW", grab("conservative bound (every input at its adverse end)"), "MW",
    "every sampled input at its adverse end (A-725, tag c); a bound with its own looseness")
put("wilks.n_95_95_first_order", m.wilks_first_order(0.95, 0.95), "",
    "smallest n with 1 - 0.95^n >= 0.95")
put("wilks.n_95_95_second_order", m.wilks_order(0.95, 0.95, 2), "",
    "smallest n for which the second largest run bounds the 95th percentile with 95 % confidence")
cat = data.reg("ch37.pie_catalogue")
bins = data.reg("ch37.freq_bins")
cls = [m.frequency_class(e["f"], float(bins["aoo_min_per_a"]), float(bins["dba_min_per_a"])) for e in cat]
put("pie.catalogue_events", len(cat), "", "teaching catalogue of A-728 (tag c)")
put("pie.catalogue_aoo", cls.count("AOO"), "", "events at or above the AOO cut-off of A-720 (c)")

path = os.path.join(c.HERE, "expected", "handover.json")
with open(path, "w", encoding="utf-8", newline="\n") as fh:
    json.dump(K, fh, ensure_ascii=False, indent=1)

ZW = "\u200b"
KEYS = [
    ("قله توان، $1.50$ دلار در نیم ثانیه، آغاز از $1$ وات، با خاموشی محک", "ria.fast_1p50.peak_MW", ".1f", r"\mathrm{MW}"),
    ("قله توان، $1.35$ دلار در نیم ثانیه، آغاز از $1$ وات، با خاموشی محک", "ria.fast_1p35.peak_MW", ".2f", r"\mathrm{MW}"),
    ("قله توان، درج با آهنگ $0.09$ دلار بر ثانیه، آغاز از $1$ وات، با خاموشی محک", "ria.slow_0p09.peak_MW", ".2f", r"\mathrm{MW}"),
    ("همان $1.50$ دلار، تأخیر فرمان $12.5$ میلی‌ثانیه", "ria.fast_1p50.peak_MW_delay_0125e-4s", ".1f", r"\mathrm{MW}"),
    ("همان $1.50$ دلار، تأخیر فرمان $100$ میلی‌ثانیه", "ria.fast_1p50.peak_MW_delay_1000e-4s", ".0f", r"\mathrm{MW}"),
    ("بیشینه دمای غلاف کانال داغ، $1.50$ دلار، با خاموشی محک؛ مدل بدون شار گرمای بحرانی", "ria.fast_1p50.hot_channel_clad_peak_C", ".1f", r"^\circ\mathrm{C}"),
    ("قله نخست دمای غلاف کانال داغ، کاهش جریان با $\\tau=25$ ثانیه، از $12$ مگاوات", "lof.exp_25s.hot_channel_clad_peak_C", ".1f", r"^\circ\mathrm{C}"),
    ("همان قله با برآورد نقطه داغ، بدبینانه", "lof.exp_25s.hot_spot_first_peak_C", ".1f", r"^\circ\mathrm{C}"),
    ("صفر شدن دبی قلب، چرخ‌طیار، از $10$ مگاوات", "lof.flywheel_10MW.reversal_s", ".0f", r"\mathrm{s}"),
    ("قله دوم دمای میانگین صفحه‌ها، همان گذرا", "lof.flywheel_10MW.second_peak_fuel_C", ".1f", r"^\circ\mathrm{C}"),
    ("زمان تخلیه تا بالای قلب، روزنه $10$ سانتی‌متری در کف", "loca.drain_time_to_core_top_h", ".2f", r"\mathrm{h}"),
    ("آهنگ گرم شدن بی‌دررو صفحه‌های قلب بی‌آب، با فرض بی‌آب شدن یکباره در $1.2$ ساعت پس از خاموشی", "loca.dry_core_adiabatic_rate_K_s", ".2f", r"\mathrm{K/s}"),
    ("آهنگ گرم شدن استخر در توان کامل، بدون چاه گرما", "sink.pool_heating_rate_10MW_K_h", ".1f", r"\mathrm{K/h}"),
    ("تعداد اجرا برای $95/95$، مرتبه یک", "wilks.n_95_95_first_order", ".0f", ""),
    ("همان، مرتبه دو", "wilks.n_95_95_second_order", ".0f", ""),
]
out = ["<!-- GENERATED by companion/ch37/handover.py; do not edit. -->\n\n",
       "| کمیت و شرط آن | مقدار | یکا | نام کلید |\n", "|:-------|--:|:--|:------|\n"]
for lab, k, sp, u in KEYS:
    shown = k.replace(".", "." + ZW).replace("_", "_" + ZW)
    out.append(f"| {lab} | ${K[k]['value']:{sp}}$ | {'$' + u + '$' if u else 'بی‌یکا'} | [{shown}]{{.ltr}} |\n")
out.append("\n: عددهایی که فصل‌های بعد از این فصل می‌خوانند. همه نتیجه آموزشی‌اند و هیچ‌کدام حد، نقطه تنظیم یا معیار پذیرش نیست {#tbl-ch37-handover}\n")
p2 = os.path.join(os.path.dirname(c.COMP), "chapters", "37", "_37-gen-handover.qmd")
with open(p2, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("".join(out))
print(f"hand-over: {len(K)} keys")
