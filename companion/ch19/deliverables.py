"""Chapter 19 hand-over to Chapter 21 (and DS-III): the plate heat source, the
heat flux and the conduction resistances, BY NAME.

Outputs: companion/ch19/expected/handover.txt, handover.json and the
generated table chapters/19/_19-gen-handover.qmd (tbl-ch19-handover).
Chapter 21 reads handover.json; every value is a teaching result.
"""
from __future__ import annotations

import json
import math
import os

from c19 import R, ROOT, Report, model, plate, ch13, ch15, k_oxide, delta_axial, read_kv
from c19 import oxide_band
from lessons_f import hot_cases


def build() -> dict:
    p = plate()
    c13 = ch13()
    kox, sox = k_oxide()
    Ht = p.H + 2 * delta_axial()
    share = 1 - p.fd
    q3 = model.q3_mean(p.P, share, p.V_meat)
    qmean = share * p.P / p.area
    h = c13["h"]
    Rm, Rc = p.a / (2 * p.km), p.c / p.kc
    Rtot = 1 / h + Rc + Rm
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    plates = {}
    for name, frl, Hx in hot_cases():
        fz = model.chopped_cosine_fz(p.H, Hx)
        q0 = qmean * frl * fz
        sw = model.s_max(dT * frl, q0, 1 / h, p.H, Hx)
        sm = model.s_max(dT * frl, q0, Rtot, p.H, Hx)
        plates[name] = {
            "F_RL": frl, "F_z": fz, "He_m": Hx, "Ht_m": Hx, "q0_W_m2": q0,
            "T_out_C": Tin + dT * frl,
            "s_wall_max_m": sw,
            "T_wall_max_C": float(model.axial_profile(sw, Tin, dT * frl, q0, 1 / h, p.H, Hx)),
            "s_meat_max_m": sm,
            "T_meat_max_C": float(model.axial_profile(sm, Tin, dT * frl, q0, Rtot, p.H, Hx))}
    return {
        "note": "Chapter 19 hand-over; teaching results, not design values. h is "
                "Chapter 21's mean-channel value (h_mean_ch20_W_m2K) and the channel "
                "flow Chapter 20's velocity, both read by name. He_m = extrapolated height (D-909; Ht_m is an alias). s is measured from the core midplane "
                "along the (downward) flow; inlet at s = -H/2.",
        "deposit_share_plate": share,
        "q3_mean_meat_W_m3": q3,
        "q3_mean_meat_all_power_W_m3": p.P / p.V_meat,
        "qpp_mean_W_m2": qmean,
        "qpp_mean_all_power_W_m2": p.P / p.area,
        "qpp_spec_hot_spot_W_m2": qmean * ch15()["product"],
        "spec_product": ch15()["product"],
        "F_RL_film_water_trap": ch15()["RL_lim"],
        "F_RL_water_rise_water_trap": R("ch19.core_estimates")["water_rise_factor"],
        "heated_area_m2": p.area,
        "meat_half_thickness_m": p.a, "clad_thickness_m": p.c,
        "k_meat_W_mK": p.km, "k_clad_W_mK": p.kc,
        "k_oxide_W_mK": kox, "k_oxide_sigma_W_mK": sox,
        "R_meat_m2K_W": Rm, "R_clad_m2K_W": Rc,
        "R_oxide_per_um_m2K_W": 1e-6 / kox,
        "oxide_band_source": "Ch 24 (D-912): Pawel lower, Griess upper; U-230 open",
        "oxide_band_hot_cycle_um": list(oxide_band()["cycle"]),
        "oxide_band_hot_life_um": list(oxide_band()["life"]),
        "oxide_mixed_ref_hot_um": list(oxide_band()["mixed"]),
        "H_m": p.H, "He_m": Ht, "Ht_m": Ht, "F_z_cosine": model.chopped_cosine_fz(p.H, Ht),
        "h_W_m2K": h, "Wcp_W_K": c13["Wcp"], "v_channel_m_s": c13["v"],
        "provisional_h_W_m2K": h, "provisional_Wcp_W_K": c13["Wcp"],
        "channels": p.n_plates, "W_channel_kg_s": c13["W"] / p.n_plates,
        "cp_J_kgK": c13["Wcp"] / c13["W"],
        "tau_plate_s": read_kv("companion/ch19/expected/l_transient.txt",
                               "late-time decay time of the gap (FV)"),
        "Bi_plate": read_kv("companion/ch19/expected/l_transient.txt", "Biot number h L / k"),
        "plate_heat_capacity_J_K": p.n_plates * p.w * p.H * 2 * (p.a * p.rho_m * p.cp_m
                                                                + p.c * p.rho_c * p.cp_c),
        "mean_channel_rise_K": dT, "T_in_C": Tin,
        "plates": plates,
        "axial_shapes": "diagrams/data/ch15-axial.csv (Chapter 15, columns p100 p67 p50 p33)",
        "formulas": {"T_center": "T_b + q''(1/h + R_clad + R_oxide + R_meat)",
                     "s_max": "Ht/pi atan(dT/(2 q0 R sin(pi H/(2 Ht))))"},
    }


def main():
    d = build()
    with open(os.path.join(ROOT, "companion/ch19/expected/handover.json"), "w",
              encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1)
    r = Report()
    r.line("Chapter 19 hand-over (teaching results; h from Ch 21, flow from Ch 20)")
    r.kv("share of E_R deposited in the plate", d["deposit_share_plate"], ".4f")
    r.kv("mean q''' in the meat", d["q3_mean_meat_W_m3"] * 1e-6, ".1f", "W/cm3")
    r.kv("mean plate heat flux q''", d["qpp_mean_W_m2"] * 1e-4, ".3f", "W/cm2")
    r.kv("  same, all power over the area", d["qpp_mean_all_power_W_m2"] * 1e-4, ".3f", "W/cm2")
    r.kv("spec hot-spot heat flux", d["qpp_spec_hot_spot_W_m2"] * 1e-4, ".2f", "W/cm2")
    r.kv("water trap: F_RL for the film drop (Ch 15)", d["F_RL_film_water_trap"], ".2f")
    r.kv("water trap: F_RL for the water rise", d["F_RL_water_rise_water_trap"], ".1f")
    r.kv("R meat a/(2 k_m)", d["R_meat_m2K_W"] * 1e6, ".3f", "1e-6 m2K/W")
    r.kv("R clad c/k_c", d["R_clad_m2K_W"] * 1e6, ".3f", "1e-6 m2K/W")
    r.kv("R oxide per micrometre", d["R_oxide_per_um_m2K_W"] * 1e6, ".4f", "1e-6 m2K/W")
    lo, hi = d["oxide_band_hot_life_um"]
    r.kv("oxide band at end of life, low (Ch 24)", lo, ".3f", "um")
    r.kv("oxide band at end of life, high (Ch 24)", hi, ".2f", "um")
    r.kv("chopped cosine F_z (delta 8 cm)", d["F_z_cosine"], ".4f")
    r.kv("h of the mean channel (Ch 21)", d["h_W_m2K"], ".0f", "W/(m2 K)")
    r.kv("channels; flow per channel", f"{d['channels']}; {d['W_channel_kg_s']:.4f}", "", "kg/s")
    r.kv("cp of the water (Ch 13)", d["cp_J_kgK"], ".1f", "J/(kg K)")
    r.kv("plate time constant (FV)", d["tau_plate_s"], ".4f", "s")
    r.kv("Biot number of the half plate", d["Bi_plate"], ".4f")
    r.kv("heat capacity of all plates", d["plate_heat_capacity_J_K"] * 1e-3, ".2f", "kJ/K")
    rows = []
    for name, v in d["plates"].items():
        rows.append([name, v["F_RL"], v["F_z"], v["q0_W_m2"] * 1e-4, v["T_wall_max_C"],
                     v["s_wall_max_m"] * 100, v["T_meat_max_C"], v["s_meat_max_m"] * 100])
    r.table(["plate", "F_RL", "F_z", "q0", "T_w max", "s_w", "T_m max", "s_m"], rows,
            ["", ".3f", ".3f", ".2f", ".2f", "+.2f", ".2f", "+.2f"])
    r.save("companion/ch19/expected/handover.txt")
    # generated reader table (no ledger ids; ids in the HTML comment above)
    sp = d["plates"]
    mp = sp["mean plate"]
    Tw_hot = d["T_in_C"] + d["F_RL_film_water_trap"] * (mp["T_wall_max_C"] - d["T_in_C"])
    lines = [
        "<!-- GENERATED by companion/ch19/deliverables.py; do not edit. "
        "Inputs: A-360 (plate model), Ch 20/21 hand-overs (velocity, h), Ch 13 cp, "
        "Ch 15 l_defs/we4_peaking, plate19.jaeri_axial_extrapolation_mm. -->",
        "",
        "| کمیت | مقدار | پایه و توضیح |",
        "|----------------|-----------|--------------------|",
        f"| سهم نهشت انرژی در صفحه | [{d['deposit_share_plate']:.3f}]{{.ltr}} | فرض محک: ۴٫۵ درصد مستقیم در آب |",
        f"| چگالی گرمای میانگین مغز $\\bar q'''$ | [{d['q3_mean_meat_W_m3'] * 1e-6:.1f} W/cm3]{{.ltr}} | بر حجم مغز؛ فقط سهم صفحه |",
        f"| شار گرمای میانگین دیواره $\\bar q''$ | [{d['qpp_mean_W_m2'] * 1e-4:.2f} W/cm2]{{.ltr}} | اگر همه توان از دیواره بگذرد: [{d['qpp_mean_all_power_W_m2'] * 1e-4:.2f} W/cm2]{{.ltr}} |",
        f"| شار گرما در نقطه داغ مشخصات | [{d['qpp_spec_hot_spot_W_m2'] * 1e-4:.2f} W/cm2]{{.ltr}} | میانگین ضربدر [{d['spec_product']:.3f}]{{.ltr}} (فصل ۱۵) |",
        f"| ضریب قله صفحه کنار تله شار پر از آب، برای افت دمای لایه مرزی | [{d['F_RL_film_water_trap']:.2f}]{{.ltr}} | برون‌یابی فصل ۱۵؛ با شبکه‌بندی ۱۲ خانه‌ای [{ch15()['RL_model']:.3f}]{{.ltr}} |",
        f"| همان ضریب، برای گرم شدن آب | نزدیک [{d['F_RL_water_rise_water_trap']:.1f}]{{.ltr}} | برآورد ما: میانگین توان دو صفحه دو طرف کانال |",
        f"| مقاومت مغز $a/(2\\kappa_\\mathrm{{m}})$ | [{d['R_meat_m2K_W'] * 1e6:.3f}e-6 m2K/W]{{.ltr}} | به ازای واحد سطح |",
        f"| مقاومت غلاف $t_\\mathrm{{c}}/\\kappa_\\mathrm{{c}}$ | [{d['R_clad_m2K_W'] * 1e6:.3f}e-6 m2K/W]{{.ltr}} | به ازای واحد سطح |",
        f"| مقاومت هر میکرومتر اکسید | [{d['R_oxide_per_um_m2K_W'] * 1e6:.4f}e-6 m2K/W]{{.ltr}} | با رسانندگی [{d['k_oxide_W_mK']:.2f} W/(m K)]{{.ltr}}؛ ضخامت را فصل ۲۴ به‌صورت بازه می‌دهد: پایان عمر [{d['oxide_band_hot_life_um'][0]:.2f}–{d['oxide_band_hot_life_um'][1]:.1f} um]{{.ltr}} |",
        f"| ضریب قله محوری کسینوس بریده | [{d['F_z_cosine']:.4f}]{{.ltr}} | $H_e=76\\ \\mathrm{{cm}}$ |",
        f"| ثابت زمانی صفحه (حل عددی) | [{d['tau_plate_s']:.4f} s]{{.ltr}} | عدد بیو نیم‌صفحه [{d['Bi_plate']:.4f}]{{.ltr}}؛ ظرفیت گرمایی همه صفحه‌ها [{d['plate_heat_capacity_J_K'] * 1e-3:.1f} kJ/K]{{.ltr}} |",
        f"| دبی هر کانال و گرمای ویژه آب | [{d['W_channel_kg_s']:.4f} kg/s; {d['cp_J_kgK']:.0f} J/(kg K)]{{.ltr}} | {d['channels']} کانال؛ سرعت از فصل ۲۰، [{d['v_channel_m_s']:.3f} m/s]{{.ltr}} |",
        f"| ضریب انتقال گرمای کانال میانگین | [{d['h_W_m2K']:.0f} W/(m2 K)]{{.ltr}} | از فصل ۲۱ |",
    ]
    names = {"mean plate": "صفحه میانگین", "spec hot plate": "صفحه داغ با ضریب‌های مشخصات",
             "ANL limiting plate": "داغ‌ترین صفحه، با بلوک آلومینیم در تله شار"}
    for name, v in sp.items():
        lines.append(
            f"| بیشینه دمای دیواره / مغز، {names[name]} | [{v['T_wall_max_C']:.2f} / "
            f"{v['T_meat_max_C']:.2f} C]{{.ltr}} | در $s=$ [{v['s_wall_max_m'] * 100:+.1f} / "
            f"{v['s_meat_max_m'] * 100:+.1f} cm]{{.ltr}} |")
    lines.append(f"| بیشینه دمای دیواره، داغ‌ترین صفحه با تله شار پر از آب | [{Tw_hot:.0f} C]{{.ltr}} | "
                 f"با ضریب [{d['F_RL_film_water_trap']:.2f}]{{.ltr}} و میله‌های بیرون؛ عدم قطعیت نقشه توان [3 K]{{.ltr}} |")
    lines += ["", ": آنچه فصل ۱۹ به فصل ۲۱ می‌دهد: چشمه گرما، شار گرما و مقاومت‌های صفحه "
              "(همه نتیجه آموزشی‌اند، نه مقدار طراحی) {#tbl-ch19-handover}", ""]
    with open(os.path.join(ROOT, "chapters/19/_19-gen-handover.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        text = "\n".join(lines)
        for plain, pretty in (("W/cm3", "W/cm\u00b3"), ("W/cm2", "W/cm\u00b2"), ("e-6 m2K/W", "\u00d710\u207b\u2076 m\u00b2K/W"),
                              ("(m2 K)", "(m\u00b2 K)"), (" um]", " \u00b5m]"), (" C]", " \u00b0C]")):
            text = text.replace(plain, pretty)
        fh.write(text)


if __name__ == "__main__":
    main()
