"""DS-III: the data table the reader starts from (tbl-ch24-ds3-inputs).

Every value is read by name from its owner chapter (through the other ds3
programs), so a change there reaches the table on the next run.

Writes expected/ds3_inputs.txt and chapters/24/_24-gen-ds3-inputs.qmd.
"""
from __future__ import annotations

from ds3_lib import R, Report, data, read_kv, sci, write_fragment
import ds3_decay
import ds3_flow
import ds3_materials

SEP = "؛ "


def m(x: float, spec: str) -> str:
    return f"${x:{spec}}$"


def ltr(text: str) -> str:
    return f"[{text}]{{.ltr}}"


# [start: rows]
def rows() -> list:
    """(task, quantity, value, where to look)."""
    fl, dc, ma = ds3_flow.solve(), ds3_decay.solve(), ds3_materials.solve()
    h19, h20, h21 = fl["h19"], fl["h20"], fl["h21"]
    be, ou, l19 = fl["two"]["bench"], fl["two"]["ours"], fl["loc19"]
    cap, heat, lof, bl = dc["cap"], dc["heat"], dc["lof"], ma["be"]
    ob, oo, g = ma["ox"]["bench"], ma["ox"]["ours"], ma["g"]
    t3 = ("1 min", "1 h", "1 d")

    def point(q: float, tb: float, h: float) -> str:
        return (f"{m(q / 1e3, '.1f')} {ltr('kW/m²')}{SEP}{m(tb, '.2f')} "
                f"{ltr('°C')}{SEP}{m(h, '.0f')} {ltr('W/(m² K)')}")

    ww = ds3_decay.nc_wall(dc["src"]["1 h"][1] * 1e3)
    pair = lambda a, b, s: f"{m(a, s)} و {m(b, s)}"       # noqa: E731
    ours, spec = "قلب ما: ", "ضریب‌های محک: "

    half_life = data.half_life("H-3", "d") / 365.25
    return [
        (1, "توان؛ سهمی که در صفحه‌ها آزاد می‌شود؛ مساحت گرمادیده",
         f"${fl['power'] / 1e6:.0f}$ مگاوات{SEP}"
         f"{m(h19['deposit_share_plate'], '.3f')}{SEP}"
         f"{m(fl['area'], '.2f')} متر مربع", "@sec-ch19-b-energy"),
        (1, "چگالی و گرمای ویژه آب در $38$ درجه",
         f"{m(fl['rho'], '.1f')} {ltr('kg/m³')}{SEP}{m(fl['cp'], '.0f')} "
         f"{ltr('J/(kg K)')}", "@sec-ch20-e-network"),
        (1, "دبی حلقه در $38$ درجه؛ سهم مجموعه‌های سوخت از آن؛ دبی یک کانال "
         "درونی",
         f"{m(float(R('hrr.coolant_flow')), '.0f')} {ltr('m³/h')}{SEP}"
         f"{m(fl['share_el'], '.4f')}{SEP}"
         f"{m(h19['W_channel_kg_s'], '.4f')} {ltr('kg/s')}",
         "@tbl-ch20-handover، @tbl-ch19-handover"),
        (1, "تعداد کانال‌ها؛ سرعت آب کانال درونی؛ سرعتی که از تقسیم مساوی همه "
         "دبی حلقه میان این کانال‌ها به دست می‌آید",
         f"${ds3_flow.N_PLATE_CH}${SEP}{m(fl['v']['inner'], '.3f')} و "
         f"{m(fl['v']['equal'], '.3f')} {ltr('m/s')}", "@tbl-ch20-handover"),
        (2, "کانال داغ قلب ما، داغ‌ترین نقطه دیواره: شار گرما؛ دمای آب؛ ضریب "
         "انتقال گرما، $h$",
         point(ou["q"], ou["Tb"], ou["h"]), "@tbl-ch21-cores"),
        (2, "کانال داغ با ضریب‌های محک، همان نقطه و همان سه کمیت",
         point(be["q"], be["Tb"], be["h"]), "@tbl-ch21-cores"),
        (2, "صفحه داغ فصل @sec-ch19 با ضریب‌های محک، ولی بدون ضریب مهندسی "
         "$1.2$؛ همان سه کمیت",
         point(l19["q"], l19["bulk"], h19["h_W_m2K"]), "@tbl-ch19-handover"),
        (3, "گرم شدن آب تا خروج: قلب ما؛ ضریب‌های محک",
         f"{m(ou['rise'], '.2f')}{SEP}{m(be['rise'], '.2f')} کلوین",
         "@tbl-ch21-cores"),
        (3, "کمترین فاصله دمای دیواره تا دمای آغاز جوشش هسته‌ای: قلب ما؛ "
         "ضریب‌های محک",
         f"{m(ou['gap'], '.2f')}{SEP}{m(be['gap'], '.2f')} کلوین",
         "@tbl-ch21-margins"),
        (3, "دمای اشباع در خروج؛ نسبت $R$ در رابطه ویتل–فورگان: گرم شدن آب "
         "در آغاز ناپایداری جریان، تقسیم بر گرم شدن تا اشباع",
         f"{m(be['Tsat_out'], '.2f')} {ltr('°C')}{SEP}{m(be['R'], '.4f')}",
         "@sec-ch21-f-whittle"),
        (3, "نسبت شار گرمای بحرانی، با رابطه میرشاک و با رابطه "
         "سودو–کامیناگا",
         ours + pair(ou["mirshak"], ou["sk"], ".2f") + SEP
         + spec + pair(be["mirshak"], be["sk"], ".2f"),
         "@tbl-ch21-margins"),
        (3, "رابطه سودو–کامیناگا، نسبت توانی که در آن آب خروجی به اشباع "
         "می‌رسد",
         ours + m(ou["r_sat"], ".2f") + SEP + spec + m(be["r_sat"], ".2f"),
         "@sec-ch21-g-sudo"),
        (4, "گرمای واپاشی پاره‌های شکافت پس از یک چرخه آموزشی "
         f"{m(dc['cycle_d'], '.2f')} روزه، کسری از توان: یک دقیقه؛ یک ساعت؛ "
         "یک روز پس از خاموشی",
         SEP.join(m(dc["src"][t][0], ".5f") for t in t3),
         "@tbl-ch22-decay-table"),
        (4, "رابطه وی–ویگنر: ضریب؛ مدت کار پیش از خاموشی",
         f"{m(WW_C, '.4f')}{SEP}{m(dc['cycle_d'], '.2f')} روز",
         "@eq-ch22-ww-op"),
        (4, "یک ساعت پس از خاموشی: افت دمای لایه مرزی در کانال میانگین",
         f"{m(ww['film'], '.2f')} کلوین", "@sec-ch22-g-core"),
        (4, "دبی گردش طبیعی قلب در همان سه لحظه",
         SEP.join(m(dc["nc"][t][1], ".3f") for t in t3) + " "
         + ltr("kg/s"), "@tbl-ch22-nccore"),
        (4, "آب استخر", m(dc["pool"]["mass_t"], ".1f") + " تن",
         "@sec-ch22-d-pool"),
        (4, "گذرای کند محک از $12$ مگاوات، دمای میانگین سوخت: قله اول؛ قله "
         "دوم",
         f"{m(lof['first fuel maximum (before the scram bites)'], '.2f')} در "
         f"ثانیه {m(lof['t_first'], '.2f')}{SEP}"
         f"{m(lof['second fuel maximum'], '.2f')} در ثانیه "
         f"{m(lof['t_second'], '.1f')}", "@tbl-ch22-lof"),
        (5, "کپسول: جرم و گرمایش اکسید تلوریم؛ جرم و گرمایش آلومینیم",
         f"{m(cap['m'], '.1f')} گرم و {m(heat['TeO2'][3], '.3f')} "
         f"{ltr('W/g')}{SEP}{m(cap['m_al'], '.2f')} گرم و "
         f"{m(heat['Al wall'][3], '.3f')} {ltr('W/g')}",
         "@sec-ch23-d-source"),
        (5, "عدم قطعیت گرمایش هدف (فرض)",
         f"{m(100 * dc['u_heat'], '.0f')} درصد", "@sec-ch23-d-source"),
        (5, "گرمای ویژه هدف؛ ظرفیت گرمایی هدف و دیواره با هم",
         f"{m(cap['cp'], '.3f')} {ltr('J/(g K)')}{SEP}{m(cap['C'], '.2f')} "
         f"{ltr('J/K')}", "@sec-ch23-h-transient"),
        (5, "دمای هدف در توان کامل، میانگین؛ مرکز؛ دمای ذوب",
         f"{m(cap['mean'], '.1f')}{SEP}{m(cap['centre'], '.1f')}{SEP}"
         f"{m(cap['melt'], '.0f')} {ltr('°C')}", "@sec-ch23-h-transient"),
        (6, "رابطه گریس، برای $\\mathrm{pH}$ میان $5.7$ و $7$: $a$؛ نمای "
         "زمان؛ $b$",
         f"{m(g['a_mil'][1] * 25.4, '.0f')} {ltr('µm')}{SEP}"
         f"{m(g['p'], '.3f')}{SEP}{m(g['b_K'], '.0f')} {ltr('K')}",
         "@sec-ch24-e-griess"),
        (6, "ساعت کار در توان کامل: یک چرخه گرم؛ عمر سوخت",
         m(ma["cyc"], ".1f") + SEP + m(ma["res"], ".0f"),
         "@sec-ch24-e-griess"),
        (6, "رابطه پاول، ضخامت اکسید پس از یک چرخه و در پایان عمر سوخت: قلب "
         "ما؛ ضریب‌های محک",
         f"{m(oo['one']['pawel'], '.3f')} و {m(oo['life']['pawel'], '.3f')}"
         f"{SEP}{m(ob['one']['pawel'], '.3f')} و "
         f"{m(ob['life']['pawel'], '.3f')} {ltr('µm')}",
         f"@sec-ch24-e-griess، با آب در نیمه گرم شدن کانال "
         f"({m(oo['tb'], '.1f')} و {m(ob['tb'], '.1f')} درجه) و بیشینه شار "
         "گرما"),
        (6, "رسانندگی گرمایی اکسید؛ بیشینه شار گرما، قلب ما و ضریب‌های محک",
         f"{m(ma['k_ox'], '.2f')} {ltr('W/(m K)')}{SEP}"
         f"{m(ou['qmax'] / 1e3, '.1f')} و {m(be['qmax'] / 1e3, '.1f')} "
         f"{ltr('kW/m²')}", "@sec-ch24-e-penalty"),
        (6, "اکسیدی که از هر واحد ضخامت فلز ساخته می‌شود؛ فاصله دو صفحه",
         m(read_kv(24, "l_plate", "oxide formed per metal eaten (Griess)"),
           ".1f") + SEP + m(read_kv(24, "l_plate", "water channel"), ".0f")
         + " " + ltr("µm"), "@sec-ch24-f-swelling"),
        (6, "سهم تورم مغز سوخت در کم شدن فاصله دو صفحه، اگر تخلخل هیچ بخشی "
         "از آن را در خود جا ندهد: صفحه میانگین؛ نقطه داغ با ضریب محوری "
         "$1.311$",
         f"{m(ma['gap']['mean plate', 'meat swelling'], '.2f')}{SEP}"
         f"{m(ma['gap']['hot-spot bound', 'meat swelling'], '.2f')} درصد",
         "@sec-ch24-f-swelling"),
        (7, "سال تا یک درصد وزنی سیلیسیم: تله شار؛ درون قلب",
         two(ma["si"]["flux trap"][1], ma["si"]["in-core"][1], ".1f"),
         "@exm-ch24-silicon"),
        (7, "شار انتگرالی سریع بریلیم: در سال؛ عدد برنامه‌ریزی (فرض)",
         f"{sci(bl['per_year'], 3)}{SEP}{sci(bl['planning'], 1)} "
         f"{ltr('cm⁻²')}", "@sec-ch24-g-swelling"),
        (7, "در لحظه خاموشی پس از ده سال کار: تریتیم؛ هلیم ۳",
         f"{sci(bl['t0'], 3)}{SEP}{sci(bl['he0'], 3)} {ltr('cm⁻³')}",
         "@sec-ch24-g-poison"),
        (7, "نیمه‌عمر تریتیم", f"{m(half_life, '.2f')} سال",
         "@sec-ch24-g-poison"),
    ]
# [end: rows]


WW_C = 0.0622                    # eq-ch22-ww-op, the published coefficient


def two(a: float, b: float, spec: str) -> str:
    return m(a, spec) + SEP + m(b, spec)


FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")


def fragment(rs: list) -> str:
    out = ["<!-- GENERATED by companion/ch24/ds3_inputs.py; do not edit.\n"
           "     Every value is read by name from Chapters 19-24. -->\n\n",
           "| کار | کمیت | مقدار | از کجا |\n",
           "|:-:|:--------------------|:----------------|:----------|\n"]
    out += [f"| {str(t).translate(FA)} | {q} | {v} | {w} |\n"
            for t, q, v, w in rs]
    out.append("\n: داده‌های کارگاه سه، همه از قلب رآکتور همایون در ده مگاوات، "
               "مگر گذرای کند محک که از $12$ مگاوات آغاز می‌شود. «قلب ما» یعنی "
               "قلب با تله شار پر از آب. "
               "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch24-ds3-inputs}\n")
    return "".join(out)


def main():
    rs = rows()
    r = Report()
    r.line("DS-III: data table of the studio (tbl-ch24-ds3-inputs)")
    r.kv("rows", len(rs))
    for t in range(1, 8):
        r.kv(f"rows for task {t}", sum(1 for x in rs if x[0] == t))
    r.kv("oxide bulk temperature rule (register)", str(
        R("ch24.ds3_oxide_state")["bulk_rise_fraction"]))
    r.save("companion/ch24/expected/ds3_inputs.txt")
    write_fragment("chapters/24/_24-gen-ds3-inputs.qmd", fragment(rs))


if __name__ == "__main__":
    main()
