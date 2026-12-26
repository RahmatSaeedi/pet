#!/usr/bin/env python3
"""Generate the book pages that are pure views of a data file.

    python tools/gen_data_appendices.py

Writes (overwrites; never edit these by hand):
  outline/_book-map.qmd                  preface map: parts, chapters, outcomes
  appendices/A-glossary.qmd              from glossary/terms-fa-en.csv
  appendices/C-nuclear-data-sheet.qmd    from data/nuclear-data.yml       (if present)
  appendices/D-homayoun-data-register.qmd from data/homayoun-register.yml (if present)
  appendices/E-worked-example-register.qmd from outline/worked-examples.yml
"""
from __future__ import annotations

import csv
import hashlib
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FA_DIGITS = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
LATIN_RUN = re.compile(r"[A-Za-z][A-Za-z0-9./+\-–]*(?: [A-Za-z0-9][A-Za-z0-9./+\-–]*)*")
FA_ORDER = "آاأإبپتثجچحخدذرزژسشصضطظعغفقکگلمنوهیئ"


def fa(n) -> str:
    return str(n).translate(FA_DIGITS)


def ltr(text: str) -> str:
    """Wrap every Latin run of a Persian sentence in an LTR span."""
    # An HTML entity made by cell() (&lt; &gt; &dollar; &vert;) is not a Latin run.
    parts = re.split(r"(&(?:lt|gt|dollar|vert);)", text)
    return "".join(p if i % 2 else LATIN_RUN.sub(lambda m: "[" + m.group(0) + "]{.ltr}", p)
                   for i, p in enumerate(parts))


# Appendix D is a LOOKUP table, so a nested register value is rendered
# readably rather than pointed away from: half of the register's 1,506
# rows hold a list of dicts or a dict, and telling a reader to open a
# YAML file for 786 of them would gut the appendix.
#
# The key to it: build the text from the string VALUES with str(), never
# from the container with repr(). repr() of a dict escapes ZWNJ as a
# literal backslash-u sequence, which reaches the reader as raw LaTeX
# (D-941's fault class in a third costume, after the literal dollar and
# the literal pipe); str() of the Persian string itself yields the real
# characters and no escape at all.
STRUCTURED = "ساختار؛ متن کامل در پرونده ثبت"
CELL_CAP = 140


def flatten(v) -> str:
    """One readable line for a nested register value."""
    if isinstance(v, dict):
        parts = [
            "%s: %s" % (k, num(x)) for k, x in v.items()
            if not isinstance(x, (dict, list))
        ]
        text = "؛ ".join(parts)
    elif isinstance(v, list):
        labels = []
        for x in v:
            if isinstance(x, dict):
                lab = x.get("fa") or x.get("name_fa") or x.get("id")
                if lab is None:
                    lab = ", ".join(
                        num(y) for y in x.values()
                        if not isinstance(y, (dict, list)))
                labels.append(str(lab))
            elif isinstance(x, list):
                # An INNER list is joined with a slash, so that a list of
                # pairs keeps its pairing: [[1, 10], [2, 19]] must read
                # "1/10، 2/19", not "1، 10، 2، 19", which silently
                # reads as six separate values.
                labels.append("/".join(
                    num(y) for y in x
                    if not isinstance(y, (dict, list))))
            else:
                labels.append(num(x))
        text = "، ".join(labels)
    else:
        return num(v)
    if not text.strip():
        return STRUCTURED
    if len(text) > CELL_CAP:
        text = text[:CELL_CAP].rstrip() + "… (" + STRUCTURED + ")"
    return text


def cell(text) -> str:
    """Make a register field safe to drop into a markdown table cell.

    The register's units are REACTIVITY DOLLARS and currency, so a bare `$`
    is ordinary there: 22 `unit` fields hold one (`$`, `$/s`, `$, s, -`).
    Pandoc reads the first `$` as the start of inline math and pairs it with
    the NEXT `$` in the file — which is usually in a LATER TABLE ROW — and
    swallows everything between, merging the two rows and printing the
    `{.ltr}` markup literally. Measured on 2026-12-03: 24 such breakages in
    `appendices/D-homayoun-data-register.qmd`, and the damage is
    PARITY-DEPENDENT, so some rows looked fine while others were destroyed.
    Nothing had caught it because the appendix volume has never been built
    and a per-chapter `lint_chapter.py NN` run does not read the appendices.

    Escaping is safe here because no register field uses intentional math:
    checked all of `data/homayoun-register.yml` and `data/register.d/*.yml`
    — 0 of the `name_fa` fields contain a `$`.

    HTML ENTITIES, not backslashes. A backslash escape (`\\$`) renders
    correctly but trips `lint_chapter.py`'s "raw LaTeX inside an LTR span"
    check, which is a check worth keeping strict. `&dollar;` and `&vert;`
    produce byte-identical LaTeX (`{\\$}`, verified with pandoc on
    2026-12-03) while containing neither a dollar nor a backslash, so the
    gate stays strict and the cell stays unambiguous.

    ANGLE BRACKETS, added 2026-12-05, for exactly the same reason one
    file later: a docstring first line reading "one expected/l_<key>.txt
    per lesson" put <key> into a cell, markdown passed it through as raw
    HTML, and the EPUB became INVALID -- an element nothing closes.
    fix_epub refused the container on its XML check, so volume 14 could
    not be produced at all and epubcheck never saw the file. One case
    book-wide; the PDF was unaffected, which is why it survived so long.
    """
    return (str(text).replace("$", "&dollar;").replace("|", "&vert;")
            .replace("<", "&lt;").replace(">", "&gt;"))


OWN_LTR = re.compile(r"\[([^\]]*)\]\{\.ltr\}")   # a name that brings its own markup
PERSIAN = re.compile("[\u0621-\u064a\u066e-\u06ef]")
SCI = re.compile(r"(?<![\w.])(-?\d+(?:\.\d+)?)e([+-]?\d+)(?![\w.])")
SMALL = "```{=latex}\n\\begingroup\\footnotesize\\setlength{\\tabcolsep}{4pt}\\bookwholetable=3\\relax\n```\n\n"
SMALL_END = "\n```{=latex}\n\\endgroup\n```\n"


def soft(text: str) -> str:
    """Let a long word without spaces break after _ . / @ - (theme/ltr.lua turns the
    zero-width space into a line-break point in print)."""
    def one(m):
        w = m.group(0)
        if len(w) < 14:
            return w
        # never inside a number: 0.003 and 2026-12-03 stay whole
        return re.sub(r"(?<=[A-Za-z])([_/@.\-])(?=[A-Za-z0-9])|(?<=[0-9])([_/@])(?=[A-Za-z0-9])",
                      lambda k: k.group(0) + "\u200b", w)
    return re.sub(r"[A-Za-z0-9_./@\-]+", one, text)


def lat(text) -> str:
    """A field without Persian letters is ONE left-to-right piece; cut into several
    pieces, its words changed places in print («p. 496; Table 7» came out reversed)."""
    text = str(text)
    if "`" in text:                                  # a code word keeps its own marks
        return "".join(p if i % 2 else (lat(p) if p.strip() else p)
                       for i, p in enumerate(re.split(r"(`[^`]+`)", text)))
    if PERSIAN.search(text):
        # names such as n_hot_cell_fans stay whole: ltr() cuts at the underscore
        parts = re.split(r"([A-Za-z][A-Za-z0-9]*(?:_[A-Za-z0-9]+)+)", text)
        return "".join(f"[{soft(p).replace('_', '&#95;')}]{{.ltr}}" if i % 2 else ltr(cell(p))
                       for i, p in enumerate(parts))
    t = soft(text)
    t = cell(t)
    for a, b in (("_", "&#95;"), ("[", "&#91;"), ("]", "&#93;"), ("*", "&#42;"), ("~", "&#126;"), ("^", "&#94;")):
        t = t.replace(a, b)
    return f"[{t}]{{.ltr}}"


def num(x) -> str:
    """A number as a reader writes it: 60.0 -> 60, 167800000000000.0 -> 1.678e14."""
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return str(x)
    a = abs(x)
    if a and (a >= 1e7 or a < 1e-3):
        m, e = f"{x:.9e}".split("e")
        return f"{m.rstrip('0').rstrip('.')}e{int(e)}"
    if float(x) == int(x):
        return str(int(x))
    return f"{x:.10g}"


def value_cell(val) -> str:
    """The value of a register row: numbers with powers of ten as mathematics."""
    text, note = flatten(val), ""
    if text.endswith("… (" + STRUCTURED + ")"):
        text, note = text[:-len(STRUCTURED) - 4], " … (" + STRUCTURED + ")"
    out, at = [], 0
    for m in SCI.finditer(text):
        before = text[at:m.start()].strip()
        if before:
            out.append(before if re.fullmatch(r"\W+", before) else lat(before))
        k, e = m.group(1), int(m.group(2))
        out.append(f"$10^{{{e}}}$" if k == "1" else f"${k}\\times10^{{{e}}}$")
        at = m.end()
    rest = text[at:].strip()
    if rest:
        out.append(rest if re.fullmatch(r"\W+", rest) else lat(rest))
    return " ".join(out).replace(" ،", "،").replace(" ؛", "؛") + note


SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹ᵐ", "0123456789m")
SUP_NUC = re.compile(r"([⁰¹²³⁴⁵⁶⁷⁸⁹]+)(ᵐ?)([A-Z][a-z]?)")
SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁺⁻", "0123456789+-")


def desup(text: str) -> str:
    """'¹⁸F' -> 'F-18', '⁹⁹ᵐTc' -> 'Tc-99m', 'H₂O' -> 'H2O' (the book's
    convention: no Unicode superscripts, which Vazirmatn partly lacks)."""
    text = SUP_NUC.sub(lambda m: f"{m.group(3)}-{m.group(1).translate(SUP)}{m.group(2).translate(SUP)}", text)
    return text.translate(SUB).translate(SUP)


def fa_key(word: str):
    return [FA_ORDER.index(ch) if ch in FA_ORDER else 100 + ord(ch) for ch in word]


def write(rel: str, text: str) -> None:
    path = os.path.join(ROOT, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    print(f"gen_data_appendices: wrote {rel}")


def load(rel: str):
    path = os.path.join(ROOT, rel)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def merged():
    """(nuclear data, register) with every overlay merged (companion/homayoun/data.py)."""
    sys.path.insert(0, os.path.join(ROOT, "companion"))
    from homayoun import data as hd
    if not os.path.exists(hd.NUCLEAR):
        return None, None
    return hd.nuclear(), hd.register()


HEAD = "<!-- GENERATED by tools/gen_data_appendices.py from {src}; do not edit. -->\n\n"


# ---------------------------------------------------------------- book map
def book_map() -> None:
    outline = load("outline/chapters.yml")
    outcomes = load("outline/outcomes-fa.yml") or {}
    out = [HEAD.format(src="outline/chapters.yml + outline/outcomes-fa.yml")]
    for p, part in enumerate(outline["parts"], 1):
        out.append("| فصل | عنوان | پس از این فصل، خواننده می‌تواند |\n|--|---------|--------------|\n")
        for ch in part["chapters"]:
            n = ch["n"]
            out.append(f"| {fa(n)} | {ltr(ch['title_fa'])} | {ltr(outcomes.get(n, ''))} |\n")
        out.append(f"\n: {ltr(part['title_fa'])} {{#tbl-preface-map-{p}}}\n\n")
    write("outline/_book-map.qmd", "".join(out))


# ---------------------------------------------------------------- glossary
def glossary() -> None:
    with open(os.path.join(ROOT, "glossary", "terms-fa-en.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    rows.sort(key=lambda r: fa_key(r["fa"]))
    out = ["# واژه‌نامه فارسی–انگلیسی {#sec-app-a}\n\n",
           HEAD.format(src="glossary/terms-fa-en.csv"),
           "هر مفهوم در کتاب فقط یک واژه فارسی دارد. این پیوست آن واژه، معادل انگلیسی، "
           "کوته‌نوشت رایج و فصلی را که واژه نخستین‌بار در آن به‌کار رفته است نشان می‌دهد. "
           "واژه‌ها به ترتیب الفبای فارسی آمده‌اند.\n\n",
           "| فارسی | English | کوته‌نوشت | فصل |\n|---|---|---|---|\n"]
    for r in rows:
        ab = r["abbr"].strip()
        abbr = f"[{ab}]{{.ltr}}" if ab and re.search(r"[A-Za-z]", ab) else (f"${ab}$" if ab else "")
        # Greek/Unicode-only abbreviations are written as math-free text
        if ab and not re.search(r"[A-Za-z]", ab):
            abbr = ab
        out.append(f"| {r['fa']} | [{r['en']}]{{.ltr}} | {abbr} | {fa(r['first_chapter'])} |\n")
    out.append("\n: واژه‌نامه {#tbl-app-a-glossary}\n")
    write("appendices/A-glossary.qmd", "".join(out))


# ---------------------------------------------------------------- WE register
TAG_FA = {"A": "تحلیلی", "N": "عددی", "D": "اندازه‌یابی", "E": "تصمیم و اقتصاد",
          "M": "اندازه‌گیری و داده", "G": "حاکمیتی"}


def we_register() -> None:
    reg = load("outline/worked-examples.yml")["examples"]
    outline = load("outline/chapters.yml")
    titles = {c["n"]: c["title_fa"] for p in outline["parts"] for c in p["chapters"]}
    done = {c["n"] for p in outline["parts"] for c in p["chapters"]
            if c.get("status") in ("written", "verified")}
    out = ["# فهرست مثال‌های حل‌شده {#sec-app-e}\n\n",
           HEAD.format(src="outline/worked-examples.yml"),
           f"کتاب {fa(len(reg))} مثال حل‌شده دارد که دامنه آن را برنامه کتاب تعیین کرده است. "
           "برای هر مثال، فصل، نوع (برچسب‌های @tbl-preface-we-tags)، داده‌ها و برنامه همراه آن "
           "آمده است."
           + ("" if all(e["chapter"] in done for e in reg) else
              " مثال‌های فصل‌هایی که هنوز نوشته نشده‌اند با عنوان انگلیسی برنامه کتاب "
              "فهرست شده‌اند.") + "\n\n"]
    out.append('| برچسب | نوع | توضیح |\n')
    out.append('|---|---|---|\n')
    out.append('| [A]{.ltr} | تحلیلی | رابطه\u200cای که با عدد به کار می\u200cرود |\n')
    out.append('| [N]{.ltr} | عددی | حل با برنامه: معادله دیفرانسیل، انتگرال\u200cگیری، مونت\u200cکارلو |\n')
    out.append('| [D]{.ltr} | اندازه\u200cیابی طراحی | حساب کردن اندازه یک جزء، یا انتخاب میان چند جزء، در سامانه\u200cای عمومی یا فرضی |\n')
    out.append('| [E]{.ltr} | تصمیم و اقتصاد | مقایسه گزینه\u200cها، هزینه، ریسک، قابلیت اطمینان |\n')
    out.append('| [M]{.ltr} | اندازه\u200cگیری و داده | تفسیر داده اندازه\u200cگیری\u200cشده، بودجه عدم قطعیت |\n')
    out.append('| [G]{.ltr} | تمرین حاکمیتی | مسئولیت\u200cها، رده\u200cبندی، کنترل واسط\u200cها |\n')
    out.append('\n')
    out.append(': برچسب\u200cهای نوع مثال {#tbl-preface-we-tags}\n')
    out.append('\n')
    out.append("نشانی برنامه‌ها درون پوشه [companion]{.ltr} است.\n\n")
    out.append(SMALL)
    chapter = None
    for e in reg:
        if e["chapter"] != chapter:
            chapter = e["chapter"]
            out.append(f"\n## فصل {fa(chapter)}: {ltr(titles[chapter])} "
                       f"{{#sec-app-e-ch{chapter:02d}}}\n\n")
            out.append("| مثال | نوع | عنوان | داده‌ها | برنامه |\n|------|-----|--------------|----------|--------|\n")
        wid = e["id"].replace("WE ", "")
        tt = e["tags"]; tt = tt if isinstance(tt, list) else str(tt).split("/")
        tags = " / ".join(TAG_FA.get(str(t).strip(), str(t).strip()) for t in tt)
        # A cross-reference is emitted per ROW, not per chapter. Chapter 5 is
        # verified, but four of its rows are `v3-draft` leftovers of the D-017
        # rewrite whose labels were renumbered away (`exm-ch05-we11`…`we14`
        # became `exm-ch05-mcdamc`, `-records` and friends). The old test
        # `chapter in done` gave those four a `@`-reference to a label that no
        # longer exists, which Quarto prints as a broken cross-reference in
        # Appendix E. Caught 2026-12-03 by a book-wide `lint_chapter.py` run;
        # a per-chapter run never reads the appendices. The same guard will
        # hold when Chapters 7 and 8 take their own v4 rewrites.
        current = str(e.get("status", "")) not in ("planned", "v3-draft")
        if e.get("title_fa"):
            title = ltr(cell(e["title_fa"]))
            ident = f"@{e['label']}" if (chapter in done and current) else fa(wid)
        else:
            title = f"[{cell(desup(e['title_en']))}]{{.ltr}}"
            ident = fa(wid)
        script = f"`{str(e['script']).removeprefix('companion/')}`" if e.get("script") else "—"
        data = lat(e["data"]) if e.get("data") else "—"
        codes = "/".join(str(t).strip() for t in tt)
        out.append(f"| {ident} | [{codes}]{{.ltr}} {tags} | {title} | {data} | {script} |\n")
    out.append(SMALL_END)
    write("appendices/E-worked-example-register.qmd", "".join(out))


# ---------------------------------------------------------------- nuclear data
def fmt_num(v) -> str:
    return f"[{v}]{{.ltr}}" if v not in (None, "") else "—"


def nuclear_sheet() -> None:
    d = merged()[0]
    if not d:
        return
    meta = d["meta"]
    out = ["# برگه داده‌های هسته‌ای {#sec-app-c}\n\n",
           HEAD.format(src="data/nuclear-data.yml"),
           "داده‌های هسته‌ای مشترک میان فصل‌ها این‌جا جمع شده‌اند. بیشتر آن‌ها از یک پایگاه داده "
           "ارزیابی‌شده آمده‌اند (برچسب «الف»)؛ هر جدول منبع خودش را می‌نویسد. "
           "برنامه‌های همراه همین داده‌ها را می‌خوانند. اگر فصلی مقدار دیگری به کار ببرد، منبع آن را در همان فصل می‌نویسد.\n\n",
           f"نسخه داده: [{meta['release']}]{{.ltr}}، تاریخ برداشت: [{meta['retrieved']}]{{.ltr}}.\n\n"]
    out.append(SMALL)
    out.append("## نیمه‌عمر و مدهای واپاشی {#sec-app-c-decay}\n\n")
    out.append("| هسته | نیمه‌عمر | مدهای واپاشی (%) | منبع |\n|--|----|-----|----------|\n")
    for name, n in d["nuclides"].items():
        h = n["half_life"]
        unc = f" ({h['unc']})" if h.get("unc") not in (None, "") else ""
        modes = ", ".join(f"{m['mode']} {m['br']}" for m in n.get("decay", []))
        out.append(f"| [{name}]{{.ltr}} | [{h['value']}{unc} {h['unit']}]{{.ltr}} | "
                   f"[{modes}]{{.ltr}} | {lat(h.get('source', ''))} |\n")
    out.append("\n: نیمه‌عمر و مدهای واپاشی {#tbl-app-c-decay}\n\n")
    em = [(k, v) for k, v in d["nuclides"].items() if v.get("beta_plus")]
    if em:
        out.append("## گسیل پوزیترون {#sec-app-c-positron}\n\n")
        out.append("| هسته | شدت β+ در هر واپاشی (%) | انرژی میانگین (keV) | انرژی بیشینه (keV) |\n"
                   "|---|---|---|---|\n")
        for k, v in em:
            b = v["beta_plus"]
            out.append(f"| [{k}]{{.ltr}} | {fmt_num(b.get('intensity'))} | "
                       f"{fmt_num(b.get('mean_keV'))} | {fmt_num(b.get('endpoint_keV'))} |\n")
        out.append("\n: گسیل پوزیترون {#tbl-app-c-positron}\n\n")
    out.append("## اضافه جرم اتمی {#sec-app-c-mass}\n\n")
    out.append("| هسته | اضافه جرم (keV) | عدم قطعیت (keV) |\n|---|---|---|\n")
    for k, v in d["mass_excess"].items():
        out.append(f"| [{k}]{{.ltr}} | [{v['value']}]{{.ltr}} | {fmt_num(v.get('unc'))} |\n")
    out.append(f"\n: اضافه جرم اتمی، [{d['meta'].get('mass_source', 'AME2020')}]{{.ltr}} "
               "{#tbl-app-c-mass}\n\n")
    out.append("## فراوانی ایزوتوپی طبیعی {#sec-app-c-abundance}\n\n")
    out.append("| ایزوتوپ | فراوانی (درصد اتمی) | منبع |\n|--|----|------------|\n")
    for k, v in d["abundance"].items():
        out.append(f"| [{k}]{{.ltr}} | [{v['value']}]{{.ltr}} | {lat(v.get('source', ''))} |\n")
    out.append("\n: فراوانی ایزوتوپی طبیعی {#tbl-app-c-abundance}\n\n")
    nx = (d.get("neutron_xs") or {}).get("nuclides") or {}
    if nx:
        out.append("## داده‌های نوترون حرارتی ([2200 m/s]{.ltr}) {#sec-app-c-neutron}\n\n")
        out.append("مقدار اصلی هر کمیت آمده است؛ مقدارهای جایگزین کتابخانه‌های دیگر و عدم قطعیت‌ها "
                   "در فایل داده است (فصل @sec-ch06).\n\n")
        out.append("| هسته | نقش | σγ (b) | σf (b) | gγ | Iγ (b) | منبع σγ |\n"
                   "|---|---|---|---|---|---|------|\n")

        def val(e, k):
            return fmt_num((e.get(k) or {}).get("value"))
        for k, e in nx.items():
            src = (e.get("sigma_g") or {}).get("source", "")
            src = src.split(" Table")[0]
            out.append(f"| [{k}]{{.ltr}} | [{e.get('role', '')}]{{.ltr}} | {val(e, 'sigma_g')} | "
                       f"{val(e, 'sigma_f')} | {val(e, 'g_g')} | {val(e, 'I_g')} | "
                       f"{fmt_num(src) if src else '—'} |\n")
        out.append("\n: داده‌های نوترون حرارتی، مقدار اصلی {#tbl-app-c-neutron}\n\n")
    xs = d.get("cross_sections") or {}
    if xs:
        out.append("## جدول‌های سطح مقطع (داده مدل، فقط آموزشی) {#sec-app-c-xs}\n\n")
        out.append("این جدول‌ها از یک کتابخانه مدل‌سازی‌شده برداشته شده‌اند و جای مقادیر توصیه‌شده "
                   "ارزیابی‌شده را نمی‌گیرند (فصل @sec-ch03). برای هر واکنش فقط بازه انرژی، تعداد "
                   "نقطه و بیشینه سطح مقطع آمده است؛ مقادیر کامل در فایل داده است.\n\n")
        out.append("| واکنش | کتابخانه | بازه انرژی (MeV) | تعداد نقطه | بیشینه (mb) |\n"
                   "|---|---|---|---|---|\n")
        for k, v in xs.items():
            e, s = v.get("E_MeV", []), v.get("xs_mb", [])
            rng = f"{min(e)}–{max(e)}" if e else "—"
            mx = f"{max(s):.0f}" if s else "—"
            out.append(f"| [{k}]{{.ltr}} | [{v.get('library', '')}]{{.ltr}} | [{rng}]{{.ltr}} | "
                       f"[{len(e)}]{{.ltr}} | [{mx}]{{.ltr}} |\n")
        out.append("\n: جدول‌های سطح مقطع، داده مدل (آموزشی) {#tbl-app-c-xs}\n\n")
    rec = d.get("cross_sections_recommended") or {}
    if rec:
        # Evaluated from measurements; printed as values, because the text computes with them.
        step = (2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 11, 12, 13, 14, 15,
                16, 18, 20, 22, 25, 30)
        out.append("## سطح مقطع توصیه‌شده {#sec-app-c-xs-rec}\n\n")
        out.append("این مقدارها از برازش بر اندازه‌گیری‌های برگزیده به دست آمده‌اند و برای حساب بازده "
                   "بر جدول مدل همان واکنش مقدم‌اند. این‌جا فقط چند نقطه آمده است. منحنی واقعی تشدیدهای "
                   "تیز دارد؛ پس میان سطرها درون‌یابی نکنید و برای انتگرال گرفتن از جدول کامل در فایل داده "
                   "استفاده کنید.\n\n")
        for i, (k, v) in enumerate(rec.items(), 1):
            pts = [(e, x) for e, x in zip(v["E_MeV"], v["xs_mb"]) if e in step]
            half = (len(pts) + 1) // 2
            out.append("| انرژی (MeV) | سطح مقطع (mb) | انرژی (MeV) | سطح مقطع (mb) |\n"
                       "|---|---|---|---|\n")
            for j in range(half):
                r = pts[half + j] if half + j < len(pts) else ("", "")
                out.append(f"| ${pts[j][0]}$ | ${pts[j][1]}$ | "
                           + (f"${r[0]}$ | ${r[1]}$ |\n" if r[0] != "" else "| |\n"))
            out.append(f"\n: سطح مقطع توصیه‌شده [{k}]{{.ltr}}. منبع: [{v['source']}]{{.ltr}} "
                       f"{{#tbl-app-c-xs-rec{i}}}\n\n")
    pa = d.get("photon_attenuation") or {}
    if pa:
        en = pa.get("energies_MeV", [])
        out.append("## ضریب تضعیف جرمی فوتون {#sec-app-c-photon}\n\n")
        out.append(f"منبع: [{pa.get('source', '')}]{{.ltr}} (ب). یکا: "
                   "$\\mathrm{cm^2/g}$؛ فصل @sec-ch02.\n\n")
        hdr = " | ".join(f"$\\mu/\\rho$ در [{e} MeV]{{.ltr}}" for e in en)
        out.append(f"| ماده | {hdr} |\n|---|" + "---|" * len(en) + "\n")
        for m, vals in (pa.get("mu_rho_cm2_g") or {}).items():
            cells = " | ".join(fmt_num(v) for v in vals)
            out.append(f"| [{m}]{{.ltr}} | {cells} |\n")
        out.append("\n: ضریب تضعیف جرمی فوتون {#tbl-app-c-photon}\n\n")
    sp = d.get("stopping_power") or {}
    if sp:
        out.append("## توان توقف پروتون و برد {#sec-app-c-stopping}\n\n")
        out.append(f"منبع: [{sp.get('source', '').split(', http')[0]}]{{.ltr}} (ب). توان توقف کل "
                   "$S/\\rho$ بر حسب $\\mathrm{MeV\\,cm^2/g}$ و برد [CSDA]{.ltr} بر حسب "
                   "$\\mathrm{g/cm^2}$؛ فصل @sec-ch03.\n\n")
        mats = [m for m in sp if isinstance(sp[m], dict) and "S_total" in sp[m]]
        cols = []
        for m in mats:
            cols += [f"$S/\\rho$ [{m}]{{.ltr}}", f"برد [{m}]{{.ltr}}"]
        out.append("| انرژی (MeV) | " + " | ".join(cols) + " |\n|---|" + "---|" * len(cols) + "\n")
        for i, e in enumerate(sp.get("E_MeV", [])):
            cells = []
            for m in mats:
                for key in ("S_total", "csda"):
                    arr = sp[m].get(key) or []
                    cells.append(fmt_num(arr[i]) if i < len(arr) else "—")
            out.append(f"| [{e}]{{.ltr}} | " + " | ".join(cells) + " |\n")
        out.append("\n: توان توقف پروتون و برد CSDA {#tbl-app-c-stopping}\n\n")
    th = {k: v for k, v in (d.get("threshold_reactions") or {}).items() if isinstance(v, dict) and "sigma_mb" in v}
    if th:
        out.append("## واکنش‌های آستانه‌ای، میانگین طیف شکافت {#sec-app-c-threshold}\n\n")
        out.append(f"منبع: [{d['threshold_reactions'].get('source', '')}]{{.ltr}} (الف)؛ فصل @sec-ch31.\n\n")
        out.append("| واکنش | سطح مقطع میانگین (mb) | عدم قطعیت (%) | فراوانی هدف (%) |\n|---|---|---|---|\n")
        for k, v in th.items():
            out.append(f"| [{k}]{{.ltr}} | {fmt_num(v['sigma_mb'])} | {fmt_num(v.get('unc_pct'))} | "
                       f"{fmt_num(v.get('abundance_pct'))} |\n")
        out.append("\n: سطح مقطع میانگین روی طیف شکافت اورانیم ۲۳۵ {#tbl-app-c-threshold}\n\n")
    kl = {k: v for k, v in (d.get("k0_library") or {}).items() if isinstance(v, dict) and "Q0" in v}
    if kl:
        out.append("## ثابت‌های روش [k0]{.ltr} {#sec-app-c-k0}\n\n")
        out.append(f"منبع: [{d['k0_library'].get('source', '')}]{{.ltr}} (الف)؛ فصل @sec-ch31.\n\n")
        out.append("| هسته یا واکنش | انرژی گاما (keV) | $k_0$ | $Q_0$ |\n|---|---|---|---|\n")
        for k, v in kl.items():
            out.append(f"| [{k.replace('_capture', '(n,γ)')}]{{.ltr}} | {fmt_num(v.get('E_keV'))} | {fmt_num(v.get('k0'))} | {fmt_num(v['Q0'])} |\n")
        out.append("\n: ثابت‌های اندازه‌گیری‌شده روش k0 {#tbl-app-c-k0}\n\n")
        if "Si-30_capture" in kl:
            out.append("برای سیلیکون ۳۰، $Q_0$ این جدول با نسبت $I_\\gamma/\\sigma_\\gamma$ در @tbl-app-c-neutron فرق دارد. "
                       "کتاب در حساب آلایش سیلیکون مقدار اندازه‌گیری‌شده این جدول را به کار می‌برد؛ دلیلش در درس "
                       "@sec-ch31-d-doping است.\n\n")
    out.append("## منابع و تاریخ برداشت {#sec-app-c-sources}\n\n")
    for k, s in meta.get("sources", {}).items():
        out.append(f"- [{k}]{{.ltr}}: [{s}]{{.ltr}}\n")
    out.append(SMALL_END)
    write("appendices/C-nuclear-data-sheet.qmd", "".join(out))


# ---------------------------------------------------------------- Homayoun register
TAG_LABEL = {"a": "(الف)", "b": "(ب)", "c": "(ج)"}


def walk(node, prefix=""):
    for k, v in node.items():
        if k == "meta":
            continue
        path = f"{prefix}.{k}" if prefix else k
        if isinstance(v, dict) and "value" in v:
            yield path, v
        elif isinstance(v, dict):
            yield from walk(v, path)


def homayoun_register() -> None:
    d = merged()[1]
    if not d:
        return
    import glob as _g
    raw = b"".join(open(p, "rb").read() for p in
                   [os.path.join(ROOT, "data", "homayoun-register.yml")]
                   + sorted(_g.glob(os.path.join(ROOT, "data", "register.d", "*.yml"))))
    sha = hashlib.sha256(raw).hexdigest()
    meta = d["meta"]
    out = ["# ثبت داده‌های پردیس همایون {#sec-app-d}\n\n",
           HEAD.format(src="data/homayoun-register.yml"),
           "داده‌های فرضی پردیس همایون و داده‌های محک رآکتور آن این‌جا جمع شده‌اند. "
           "ستون آخر نام هر داده را در پرونده ثبت می‌نویسد و سر ستون نام گروه آن را؛ برنامه‌ها داده را با همین دو نام می‌خوانند. "
           "عددهایی که فقط در یک مثال یا تمرین می‌آیند همان‌جا نوشته شده‌اند، نه در این پیوست. هر سطر برچسب "
           "نوع داده دارد: (ب) پارامتر یک محک یا مرجع باز، (ج) مقدار فرضی آموزشی. هر "
           "تغییر یک نسخه تازه می‌سازد و نتیجه‌های وابسته در [data/RELEASES.md]{.ltr} فهرست "
           "می‌شوند.\n\n",
           f"نسخه ثبت: [{meta['release']}]{{.ltr}} — چکیده [SHA-256]{{.ltr}}: "
           f"[{sha[:16]}…]{{.ltr}}\n\n"]
    out.append(SMALL)
    for group, node in d.items():
        if group == "meta":
            continue
        gtitle = node.get("title_fa", group) if isinstance(node, dict) else group
        out.append(f"## {ltr(gtitle)} {{#sec-app-d-{group}}}\n\n")
        out.append("| کمیت | مقدار | یکا | نوع | منبع یا فرض | نام در " f"`{group}` |\n"
                   "|------------|-----------|------|---|-----------|----------|\n")
        for path, e in walk({k: v for k, v in node.items() if k != "title_fa"}, group):
            val = e["value"]
            note = e.get("source") or e.get("ledger") or ""
            short = path[len(group) + 1:] if path.startswith(group + ".") else path
            unit = str(e.get("unit") or "").strip()
            out.append(f"| {lat(OWN_LTR.sub(lambda m: m.group(1), e.get('name_fa', '')))} | {value_cell(val)} | "
                       f"{lat(unit) if unit not in ('', '-') else '—'} | "
                       f"{TAG_LABEL.get(e.get('tag', ''), e.get('tag', ''))} | "
                       f"{lat(note) if note else '—'} | `{short}` |\n")
        out.append(f"\n: {ltr(gtitle)} {{#tbl-app-d-{group}}}\n\n")
    out.append(SMALL_END)
    write("appendices/D-homayoun-data-register.qmd", "".join(out))


def companion_scripts() -> None:
    """Appendix F: every companion program, chapter by chapter, with the first
    line of its docstring (the programs themselves are printed in the chapters)."""
    import ast
    import glob
    out = ["# اسکریپت‌های پایتون همراه {#sec-app-f}\n\n",
           HEAD.format(src="companion/**/*.py"),
           "همه عددهای کتاب با برنامه‌های پایتون این پیوست حساب شده‌اند. هر برنامه ورودی‌هایش را از "
           "[data/nuclear-data.yml]{.ltr} و [data/homayoun-register.yml]{.ltr} می‌خواند و خروجی‌اش را در "
           "[companion/chNN/expected]{.ltr} می‌نویسد؛ جدول‌ها و عددهای متن از همین خروجی‌ها آمده‌اند. آزمون‌های واحد در "
           "[companion/tests]{.ltr} هستند و با [python -m pytest companion]{.ltr} اجرا می‌شوند. "
           "هر فصل پوشه خودش را دارد، مثلاً [companion/ch05]{.ltr}، و جدول‌ها فقط نام فایل را می‌نویسند. برنامه‌ها "
           "فقط به [NumPy]{.ltr}، [SciPy]{.ltr} و [PyYAML]{.ltr} نیاز دارند. "
           "همه این برنامه‌ها و کد منبع کتاب در نشانی "
           "[github.com/RahmatSaeedi/pet](https://github.com/RahmatSaeedi/pet){.ltr} در دسترس‌اند.\n\n",
           SMALL,
           "## کتابخانه مشترک {#sec-app-f-lib}\n\n",
           "| فایل | کار |\n|------|--------------|\n"]

    def first_line(path):
        try:
            doc = ast.get_docstring(ast.parse(open(path, encoding="utf-8").read())) or ""
        except SyntaxError:
            doc = ""
        para = re.sub(r"\s+", " ", re.split(r"\n\s*\n", doc.strip())[0])
        sent = re.split(r"(?<=[a-z0-9)\]][.;])\s", para)[0].rstrip(";")
        return sent if len(sent) <= 190 else sent[:190].rsplit(" ", 1)[0] + " …"

    for p in sorted(glob.glob(os.path.join(ROOT, "companion", "homayoun", "*.py"))):
        name = os.path.basename(p)
        if name == "__init__.py":
            continue
        out.append(f"| `{name}` | {lat(first_line(p)) if first_line(p) else '—'} |\n")
    out.append("\n: کتابخانه مشترک [homayoun]{.ltr} {#tbl-app-f-lib}\n\n")
    for d in sorted(glob.glob(os.path.join(ROOT, "companion", "ch[0-9][0-9]"))):
        ch = int(os.path.basename(d)[2:])
        out.append(f"## فصل {fa(ch)} {{#sec-app-f-ch{ch:02d}}}\n\n")
        out.append("| فایل | کار |\n|------|--------------|\n")
        for p in sorted(glob.glob(os.path.join(d, "*.py"))):
            out.append(f"| `{os.path.basename(p)}` | "
                       f"{lat(first_line(p)) if first_line(p) else '—'} |\n")
        out.append(f"\n: برنامه‌های فصل {fa(ch)} {{#tbl-app-f-ch{ch:02d}}}\n\n")
    out.append(SMALL_END)
    write("appendices/F-companion-scripts.qmd", "".join(out))


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
    book_map()
    glossary()
    we_register()
    nuclear_sheet()
    homayoun_register()
    companion_scripts()
    return 0


if __name__ == "__main__":
    sys.exit(main())
