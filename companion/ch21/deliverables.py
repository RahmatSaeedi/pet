"""Chapter 21 hand-over (D-908): the hot-channel results later chapters
(Ch 22, DS-III) read BY NAME. Writes companion/ch21/expected/handover.json,
handover.txt and the generated table chapters/21/_21-gen-handover.qmd.
Teaching results - not design values; no number is a limit."""
from __future__ import annotations

import json
import os

import common as c
from common import Report, ROOT, R
import lessons_fghi as L


def main():
    s, r = L.base()
    p = c.hot_channel(s)
    j = max(range(len(p["z"])), key=lambda k: p["Tw"][k])
    res = L.combine()
    mixed = res["mixed"]
    h = {
        "note": "Chapter 21 hand-over; teaching results, not design values, not limits. "
                "Benchmark spec factors 1.4 x 1.5 x 1.2 (TECDOC-643 G-0); Ch 20 velocity and pressure; "
                "Ch 19 fuel share and axial shape (H_e 0.63 m); Dittus-Boelter; Bergles-Rohsenow; "
                "Whittle-Forgan eta 32.5 on the heated diameter; Mirshak with heated-exit subcooling.",
        "sources": c.sources(),
        "v_hot_channel_m_s": s["v_nom"],
        "dT_rise_hot_K": p["dT_rise"], "T_out_hot_C": p["T_out"],
        "q_peak_W_m2": max(p["q"]), "Tw_max_C": p["Tw"][j], "z_Tw_max_m": p["z"][j],
        "h_midplane_W_m2K": p["h"][len(p["z"]) // 2],
        "onb_gap_K": r["gap"], "onb_power_ratio": r["onb"], "ofi_power_ratio": r["ofi"],
        "R_whittle_forgan": r["R_wf"], "chfr_mirshak": r["chfr_m"], "chfr_sudo_kaminaga": r["chfr_sk"],
        "mixed_factors": {"Fq": mixed[0], "Fbulk": mixed[1], "Ffilm": mixed[2]},
        "mixed_onb_power_ratio": mixed[3]["onb"], "mixed_Tw_max_C": mixed[3]["Tw_max"],
    }
    # Our own core (water-filled flux trap, Ch 15/19 factors read by name,
    # engineering factor 1.2 as ANL): a SECOND hot channel, published beside
    # the specification chain above and never mixed with it.
    import lessons_d as D
    s_wt, f = D.water_trap_state()
    pw = c.factored(s_wt, f["Fq"], f["Fbulk"], f["Ffilm"])
    rw = c.ratios(s_wt, f["Fq"], f["Fbulk"], f["Ffilm"])
    jw = max(range(len(pw["z"])), key=lambda k: pw["Tw"][k])
    h.update({
        "note_water_trap": "Keys *_water_trap: hot channel of the core with the WATER-FILLED trap "
                           "(Ch 19 hand-over F_RL_film_water_trap on flux and film, "
                           "F_RL_water_rise_water_trap on the water rise, F_z_cosine with He_m), "
                           "engineering factor 1.2 on both as ANL; same velocity, pressure and "
                           "correlations as the specification chain. Not the aluminium-block core.",
        "Tw_max_water_trap_C": pw["Tw"][jw], "z_Tw_max_water_trap_m": pw["z"][jw],
        "q_peak_water_trap_W_m2": max(pw["q"]), "T_out_water_trap_C": pw["T_out"],
        "onb_gap_water_trap_K": rw["gap"], "onb_power_ratio_water_trap": rw["onb"],
        "ofi_power_ratio_water_trap": rw["ofi"], "chfr_mirshak_water_trap": rw["chfr_m"],
        "chfr_sudo_kaminaga_water_trap": rw["chfr_sk"],
    })
    # h for Chapter 19 (and others): Dittus-Boelter, properties at the bulk
    # temperature; the mean channel with the 551-channel velocity (Ch 13 basis)
    # and with the Ch 20 inner-channel velocity, both at the mean coolant
    # temperature of the core (inlet + half the 10 MW core rise)
    from lessons_b import mean_state
    m = mean_state()
    g = c.geometry()
    def h_at(v, T):
        rho, mu, k, cp = (c.props(T, x) for x in ("rho", "mu", "k", "cp"))
        import model as md
        return md.h_from_nu(md.nu_dittus_boelter(md.reynolds(rho, v, g["Dh"], mu),
                                                 md.prandtl(cp, mu, k)), k, g["Dh"])
    h.update({
        "h_correlation": "Dittus-Boelter 0.023 Re^0.8 Pr^0.4, bulk properties, D_h 4.315 mm",
        "T_mean_coolant_C": m["Tm"],
        "h_mean_v551_W_m2K": m["h"],
        "h_mean_ch20_W_m2K": h_at(s["v_nom"], m["Tm"]),
        "h_hot_channel_profile": {"z_m": p["z"][::20], "h_W_m2K": p["h"][::20]},
    })
    path = os.path.join(ROOT, "companion/ch21/expected/handover.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, indent=1)
    rep = Report()
    rep.line("Chapter 21 hand-over (teaching results; not limits)")
    for key, lab, spec in (("v_hot_channel_m_s", "hot-channel velocity m/s", ".3f"),
                           ("dT_rise_hot_K", "hot-channel coolant rise K", ".2f"),
                           ("Tw_max_C", "maximum wall temperature C", ".2f"),
                           ("onb_gap_K", "smallest T_ONB - T_w K", ".2f"),
                           ("onb_power_ratio", "ONB power ratio", ".3f"),
                           ("ofi_power_ratio", "OFI power ratio", ".3f"),
                           ("chfr_mirshak", "CHF ratio Mirshak", ".2f"),
                           ("chfr_sudo_kaminaga", "CHF ratio Sudo-Kaminaga", ".2f"),
                           ("mixed_onb_power_ratio", "ONB ratio, mixed factors", ".3f"),
                           ("h_mean_v551_W_m2K", "h mean channel, v 3.400 (Ch 13)", ".0f"),
                           ("h_mean_ch20_W_m2K", "h mean temp., Ch 20 velocity", ".0f"),
                           ("h_midplane_W_m2K", "h hot channel midplane", ".0f")):
        rep.kv(lab, h[key], spec)
    rep.save("companion/ch21/expected/handover.txt")
    rep.kv("wall max, water-trap core", h["Tw_max_water_trap_C"], ".2f")
    rep.kv("ONB power ratio, water-trap core", h["onb_power_ratio_water_trap"], ".3f")
    rep.save("companion/ch21/expected/handover.txt")
    # Reader table (D-013: generated). Two columns: the specification chain
    # (published keys) and our water-trap core (keys *_water_trap).
    two = [("بیشینه شار گرما", f"{h['q_peak_W_m2'] / 1e3:.1f}", f"{h['q_peak_water_trap_W_m2'] / 1e3:.1f}", "kW/m2"),
           ("دمای آب در خروج کانال", f"{h['T_out_hot_C']:.2f}", f"{h['T_out_water_trap_C']:.2f}", "C"),
           ("بیشینه دمای دیواره", f"{h['Tw_max_C']:.2f}", f"{h['Tw_max_water_trap_C']:.2f}", "C"),
           ("کمترین فاصله تا آغاز جوشش", f"{h['onb_gap_K']:.2f}", f"{h['onb_gap_water_trap_K']:.2f}", "K"),
           ("نسبت توان آغاز جوشش هسته‌ای", f"{h['onb_power_ratio']:.3f}", f"{h['onb_power_ratio_water_trap']:.3f}", "-"),
           ("نسبت توان آغاز ناپایداری جریان", f"{h['ofi_power_ratio']:.3f}", f"{h['ofi_power_ratio_water_trap']:.3f}", "-"),
           ("نسبت شار گرمای بحرانی، میرشاک", f"{h['chfr_mirshak']:.2f}", f"{h['chfr_mirshak_water_trap']:.2f}", "-"),
           ("نسبت شار گرمای بحرانی، سودو–کامیناگا", f"{h['chfr_sudo_kaminaga']:.2f}", f"{h['chfr_sudo_kaminaga_water_trap']:.2f}", "-")]
    out = ["<!-- GENERATED by companion/ch21/deliverables.py; do not edit. -->", "",
           "| کمیت | کانال داغ با ضریب‌های محک | کانال داغ قلب ما (تله شار پر از آب) | یکا |",
           "|:-----------------------|:----------|:----------|:------|"]
    for a, b, w, u in two:
        out.append(f"| {a} | ${b}$ | ${w}$ | [{u}]{{.ltr}} |")
    out.append("")
    out.append(": دو کانال داغ در $10\\ \\mathrm{MW}$، هر دو با ضریب مهندسی $1.2$ به روش [ANL]{.ltr} و سرعت و فشار فصل @sec-ch20. "
               "ستون اول عددهای منتشرشده فصل است. نتیجه آموزشی — مقدار طراحی نیست؛ هیچ‌کدام حد یا معیار پذیرش نیست. {#tbl-ch21-handover}")
    out.append("")
    one = [("سرعت آب کانال داغ", f"{h['v_hot_channel_m_s']:.3f}", "m/s", "فصل ۲۰"),
           ("ضریب $h$ کانال میانگین، سرعت فصل ۲۰", f"{h['h_mean_ch20_W_m2K']:.0f}", "W/(m2 K)", "این فصل؛ فصل‌های ۱۹ و ۲۴ آن را می‌خوانند"),
           ("ضریب $h$ کانال میانگین، سرعت ساده ۵۵۱ کانال", f"{h['h_mean_v551_W_m2K']:.0f}", "W/(m2 K)", "این فصل؛ پایه $3.400$ متر بر ثانیه، بی کنارگذر؛ فصل ۲۲ آن را می‌خواند"),
           ("گرم شدن آب کانال داغ با ضریب‌های محک", f"{h['dT_rise_hot_K']:.2f}", "K", "این فصل"),
           ("نسبت توان آغاز جوشش هسته‌ای با ضریب‌های آمیخته آموزشی", f"{h['mixed_onb_power_ratio']:.3f}", "-", "این فصل"),
           ("بیشینه دمای دیواره با ضریب‌های آمیخته آموزشی", f"{h['mixed_Tw_max_C']:.2f}", "C", "این فصل")]
    out += ["| کمیت | مقدار | یکا | توضیح |", "|:-----------------------|:----------|:------|:--------------|"]
    for a, b, u, o in one:
        out.append(f"| {a} | ${b}$ | [{u}]{{.ltr}} | {o} |")
    out.append("")
    out.append(": عددهای دیگری که فصل‌های بعد به نام می‌خوانند. نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch21-handover2}")
    text = "\n".join(out)
    for plain, pretty in (("W/(m2 K)", "W/(m\u00b2 K)"), ("kW/m2", "kW/m\u00b2"), ("[C]", "[\u00b0C]")):
        text = text.replace(plain, pretty)
    with open(os.path.join(ROOT, "chapters/21/_21-gen-handover.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
