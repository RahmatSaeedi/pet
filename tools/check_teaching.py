#!/usr/bin/env python3
"""Teaching-standard audit for a chapter, or for the whole book.

    python tools/check_teaching.py 3     # chapter 3
    python tools/check_teaching.py       # every chapter that is not a stub

The no-argument form exists because this tool spent 30 chapters answering
only the question a writer asks about its own chapter. `lint_chapter.py` has
had a book-wide mode all along, and running it that way found 32 errors no
per-chapter run could see (D-941); this is the same gate in the same shape.
See also D-923, where the per-chapter form reported "0 hard failures"
truthfully while four of Ch 27's lessons had never been audited at all.

Per lesson (#### headings in the theory files _NN-b … _NN-l AND the `zz`
design studios -- see `theory()`, which includes both deliberately; this
line said "_NN-b … _NN-j" until 2026-12-04 and both halves were stale,
which is how the coordinator came to tell a writer that the word floor
does not reach a studio file at all, D-1006(b)):
  * required markers «چرا مهم است؟», «خواندن رابطه» (if the lesson has a
    labelled equation) and «بررسی درک»;
  * Persian words (floor 1,200, the brief's own floor, reported with the
    deficit and NOT a hard failure — see D-923 and D-932(e));
  * code blocks (at most one).
Per chapter:
  * «نقشه فصل», «جمع‌بندی فصل», «معادله‌های کلیدی فصل», «پاسخ بررسی درک»;
  * every labelled display equation followed within 14 lines by «که در آن»
    or «نمادها همان» (or «نمادها:»);
  * phrases that skip steps («به‌سادگی می‌توان», «پس از کمی جبر», …);
  * counts of «ریاضی لازم» and «اشتباه رایج» boxes; words per labelled
    equation in the theory files.
Exit code 1 when a hard rule fails. The numbers are a floor; the reader
review is the real test.
"""
from __future__ import annotations

import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FA_WORD = re.compile(r"[؀-ۿ‌]+")
SKIP = ["به‌سادگی می‌توان", "به سادگی می‌توان", "به‌آسانی می‌توان", "پس از کمی جبر",
        "با کمی جبر", "می‌توان نشان داد", "واضح است که", "بدیهی است", "روشن است که",
        "پس از ساده‌سازی", "خواننده می‌تواند بررسی کند"]
EXPLAIN = ("که در آن", "نمادها همان", "نمادها:", "در این رابطه")
MIN_WORDS = 1200   # the brief's floor; was 900, which printed OK
                   # for lessons 300 words short of it (Ch 26 had four)

# Lesson length must be judged against the chapter's OWN CLASS, because D-017
# sets elastic targets by type and the page floor is what labels the type:
# theory ~150 pp, applied ~110-130, design ~90. Measured over the 35 written
# chapters, keyed by floor -> (median of chapter medians, fraction of lessons
# within 10% of the word floor):
#
#     110 (applied)   1280 words   59% near the floor
#     130             1370 words   38%
#     150 (theory)    1487 words   16%
#
# This table exists because the first version of this check warned on an
# ABSOLUTE 80% and would have flagged four of the seven applied chapters,
# Ch 32 at 17 of 18 among them. I had also told Ch 35 it held "the lowest
# median in the book" -- true, and meaningless, since its 1280 is exactly the
# median of its own class while the chapters I compared it against carry a
# 150-pp theory floor. That is D-924's fault (a statistic without its
# comparison base) and D-947's (a trend that looks like a defect and is not),
# committed in the gate written to enforce them.
CLASS_NORM = {90: (1292, 0.50), 110: (1280, 0.59), 130: (1370, 0.38), 150: (1487, 0.16)}


def page_floor(chapter) -> int | None:
    """The chapter's page target from the outline, which labels its type."""
    try:
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import booklib
        for ch in booklib.chapters(booklib.load_outline()):
            if int(ch["n"]) == int(chapter):
                return int(ch.get("pages")) if ch.get("pages") else None
    except Exception:
        return None
    return None


def is_v5(chapter) -> bool:
    """Rewritten to outline/readability-standard.md (`style: v5` in the outline)."""
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import booklib
    return any(int(ch["n"]) == int(chapter) and ch.get("style") == "v5"
               for ch in booklib.chapters(booklib.load_outline()))


def words(text: str) -> int:
    text = re.sub(r"```.*?```", " ", text, flags=re.S)
    text = re.sub(r"\$\$.*?\$\$", " ", text, flags=re.S)
    return len(FA_WORD.findall(text))


def lesson_parts(text: str) -> list[str]:
    """Each `####` lesson, ending at the next heading of level 2-4.

    This replaces `re.split(r"(?m)^#### ", text)`, which ran a lesson on to
    the next `####`. In a theory file that IS the next lesson and the split
    was exact -- measured book-wide, not one theory lesson's count changes.
    In a DESIGN STUDIO it is wrong: a «نتیجه وظیفه N» `###` sits between
    lessons, so every lesson swallowed it, and the LAST lesson swallowed the
    whole back matter (CDR section, open items, decision record, review
    questions, links, boundary review).

    What that cost: DS-VI's `l-base` was reported **2,900 words against a true
    531**, and DS-VII's `l-ledger` **3,117 against 634** -- so the gate
    printed `OK` on a 531-word lesson, and the studio class norm I derived
    from its output was wrong in the direction that matters (D-1006). Nine
    lessons book-wide were inflated past the floor, seven in DS-VI and two in
    DS-VII; `zz` files are audited deliberately (D-969), which is why this
    reached a gate's output rather than only a scratch measurement.

    A heading inside a `:::` fenced div does not end a lesson.
    """
    lines = text.split("\n")
    fence = 0
    heads: list[int] = []
    starts: list[int] = []
    for i, line in enumerate(lines):
        if line.startswith(":::"):
            fence = max(fence - 1, 0) if line.strip() == ":::" else fence + 1
            continue
        if fence:
            continue
        m = re.match(r"(#{2,4}) ", line)
        if m:
            heads.append(i)
            if len(m.group(1)) == 4:
                starts.append(i)
    out = []
    for s in starts:
        end = next((h for h in heads if h > s), len(lines))
        out.append("\n".join([lines[s][5:]] + lines[s + 1:end]))
    return out


def run_chapter(chapter) -> int:
    nn = f"{int(chapter):02d}"
    if is_v5(chapter):
        # The author dropped length floors (2026-12-11) and the v5 standard
        # dropped the fixed marker phrases, so nothing below applies.
        print(f"chapter {nn}: v5; use tools/check_readability.py {int(chapter)}")
        return 0
    files = sorted(glob.glob(os.path.join(ROOT, "chapters", nn, f"_{nn}-*.qmd")))
    files = [f for f in files if "-gen-" not in f]
    if not files:
        print(f"check_teaching: no section files for chapter {nn}")
        return 1
    alltext = {f: open(f, encoding="utf-8").read() for f in files}
    whole = "\n".join(alltext.values())
    hard = 0

    def theory(f):
        # A lesson group may carry a digit (_27-g1-, _28-e2-, _25-i2-);
        # generated fragments (_NN-gen-*) are not lessons and still skip.
        #
        # The range is b..l, not b..j. D-923 widened this pattern for the
        # DIGIT and left the LETTER RANGE alone, and Ch 32 is the first
        # chapter to need more than nine theory groups -- which D-004 always
        # allowed ("as many letters as needed"). The result was that
        # `_32-k-hotcell.qmd` (769 words) and `_32-l-patient.qmd` (1,091)
        # were audited by NO tool while the chapter reported "0 hard
        # failures", and they carry the hot-cell and patient numbers Ch 34
        # and Ch 35 read. Found by Ch 32's review-1.
        #
        # b..l is not another arbitrary wall: D-004 gives `a` to the goals,
        # `k` to the derivations and `m` onward to the worked examples, so
        # b..l IS the whole span available to theory. The derivations file is
        # excluded by NAME -- it exists in all 35 chapters and holds `###`
        # sections, never `####` lessons.
        #
        # Deliberately NOT "any file containing a ####": measured book-wide,
        # that rule adds 21 false lessons of 34-172 words, because Ch 30's
        # `_30-w3-answers-*.qmd` use `####` for check-question answers, and
        # it drops the eight `_NN-b-map.qmd` files that currently feed the
        # theory word count. Narrow inclusion plus the loud warning below
        # catches the CLASS without inventing defects in a merged chapter.
        base = os.path.basename(f)
        if "-derivations" in base:
            return False
        # `zz` is the DESIGN STUDIO, not back matter, and DS-V puts real
        # `####` lessons there. It was excluded twice over (D-969).
        return re.match(rf"_{nn}-(?:[b-l]\d?|zz)-", base) is not None

    # lessons
    print(f"== lessons (chapter {nn})")
    th_words = th_eqs = 0
    lesson_words: list[int] = []
    for f in files:
        if not theory(f):
            continue
        text = alltext[f]
        th_words += words(text)
        th_eqs += len(re.findall(r"\$\$\s*\{#eq-", text))
        for part in lesson_parts(text):
            title = part.splitlines()[0][:50]
            w = words(part)
            code = len(re.findall(r"```\{\.python", part))
            has_eq = bool(re.search(r"\$\$\s*\{#eq-", part))
            miss = [m for m, need in (("چرا مهم است؟", True), ("خواندن رابطه", has_eq),
                                      ("بررسی درک", True)) if need and m not in part]
            flags = []
            if miss:
                flags.append("missing " + "، ".join(miss))
            if w < MIN_WORDS:
                flags.append(f"{w} words, {MIN_WORDS - w} short of {MIN_WORDS}")
            if code > 1:
                flags.append(f"{code} code blocks")
            hard += bool(miss) + (code > 1)
            lesson_words.append(w)
            print(f"  {'OK ' if not flags else '!! '}{os.path.basename(f)} | {title} | {w} words"
                  + ("" if not flags else " | " + "; ".join(flags)))

    # Narrow inclusion cannot anticipate the next structure, so when a file
    # holds #### lessons the theory test does not reach, SAY SO. This is the
    # standing answer to Ch 32's review-1, which argued that "a gate repaired
    # against the specific case that broke it stays broken against the class":
    # widening b..j to b..l fixes Ch 32, and this warning is what fixes the
    # class. Back-matter files (u..z) legitimately use #### for check-question
    # answers -- Ch 30 has 21 of them -- so they are excluded by role.
    unseen = [os.path.basename(f) for f in files
              if not theory(f)
              and "-derivations" not in os.path.basename(f)
              # Single-letter back matter u..z (with an optional digit, as
              # `w2`) legitimately uses `####` for answers. `zz` does NOT
              # match this, so a studio can never again be skipped in
              # silence -- the hole was inside this very guard (D-969).
              and not re.match(rf"_{nn}-[u-z]\d?-", os.path.basename(f))
              and re.search(r"(?m)^#### ", alltext[f])]
    if unseen:
        print("== !! #### lessons in files the theory test does not reach:")
        for b in unseen:
            print(f"  !! {b} — never audited; widen theory() or rename it")
        hard += len(unseen)

    # The floor is reported WITH ITS MARGIN, because a pass without its margin
    # can be satisfied without being met (D-924's rule, argued again by Ch 35's
    # review-1: 21 lessons inside a 126-word band just above the floor produced
    # 21 "OK"s and told the coordinator nothing — the signature of writing to
    # the gate, where D-900 asks for floors to be exceeded).
    if lesson_words:
        ws = sorted(lesson_words)
        med = ws[len(ws) // 2] if len(ws) % 2 else (ws[len(ws) // 2 - 1]
                                                    + ws[len(ws) // 2]) // 2
        near = sum(1 for w in ws if w < MIN_WORDS * 1.10)
        print(f"== lesson length: min {ws[0]}, median {med}, max {ws[-1]}; "
              f"{near} of {len(ws)} within 10% of the {MIN_WORDS} floor")
        floor = page_floor(chapter)
        norm = CLASS_NORM.get(floor)
        if norm:
            cls_med, cls_near = norm
            print(f"   class norm ({floor} pp): median {cls_med}, "
                  f"{cls_near * 100:.0f}% of lessons near the floor")
            # Warn only where the chapter is materially below its OWN class.
            if len(ws) >= 5 and (med < 0.95 * cls_med
                                 or near / len(ws) > cls_near + 0.20):
                print(f"  note: median {med} against a class median of "
                      f"{cls_med}, and {near}/{len(ws)} near the floor "
                      f"against a class {cls_near * 100:.0f}% — thin for its "
                      "type; deepen lessons rather than adding them (D-900)")

    # chapter-level markers
    print("== chapter")
    for m in ("نقشه فصل", "جمع‌بندی فصل", "معادله‌های کلیدی فصل", "پاسخ بررسی درک"):
        ok = m in whole
        hard += not ok
        print(f"  {'OK ' if ok else '!! '}{m}")
    boxes = len(re.findall(r"^#{2,}\s*ریاضی لازم", whole, re.M))
    mentions = whole.count("ریاضی لازم") - boxes
    print(f"  «ریاضی لازم» boxes: {boxes} "
          f"(+{mentions} prose mentions, not boxes); "
          f"«اشتباه رایج»: {whole.count('اشتباه رایج')}")
    # A box count must travel with its OUTWARD-LINK count. A chapter with
    # MANY boxes and NO outward links is re-teaching mathematics a verified
    # sibling already boxes -- and the bare count reads it as exemplary,
    # which is the inverse of the low-count/high-link case already recorded.
    nn_self = int(nn)
    _bx = re.compile(r"^(#{2,})\s*ریاضی لازم", re.M)
    _any = re.compile(r"^#{2,}\s", re.M)
    # A ':::' callout terminator is NOT a heading, so a window ending
    # only at the next heading runs PAST the box and credits it with
    # every @sec- link in the REST of the lesson. Measured at the fix:
    # inflated 252/533 (47%) against a true 165/533 (31%), with 44
    # chapters overcounted. Two coordinator rulings had already been
    # made on the wrong figure before a reviewer caught it.
    _end = re.compile(r"^:::\s*$", re.M)
    _out = re.compile(r"@sec-ch(\d+)")
    linked, unlinked = 0, []
    for _m in _bx.finditer(whole):
        _pos = _m.start()
        _cand = [len(whole)]
        for _h in _any.finditer(whole, _pos + 1):
            _cand.append(_h.start())
            break
        for _e in _end.finditer(whole, _pos + 1):
            _cand.append(_e.start())
            break
        _nxt = min(_cand)
        _body = whole[_pos:_nxt]
        _refs = {int(x) for x in _out.findall(_body)} - {nn_self}
        if _refs:
            linked += 1
        else:
            unlinked.append(_body.splitlines()[0].strip()[:58])
    print(f"  of those boxes, {linked} link outward to another chapter, "
          f"{len(unlinked)} do not (a report, not a failure)")
    for _u in unlinked[:6]:
        print(f"      no outward link: {_u}")
    print(f"  theory words {th_words}; labelled equations {th_eqs}; "
          f"words per equation {th_words / max(th_eqs, 1):.0f}")

    # equations without a symbol explanation
    bad = []
    for f, text in alltext.items():
        lines = text.splitlines()
        for i, line in enumerate(lines):
            if re.match(r"^\$\$\s*\{#eq-", line.strip()):
                window = "\n".join(lines[i + 1:i + 15])
                if not any(e in window for e in EXPLAIN):
                    lab = re.search(r"#(eq-[\w-]+)", line).group(1)
                    bad.append(f"{os.path.basename(f)}:{i + 1} {lab}")
    hard += len(bad)
    print(f"== equations without «که در آن»: {len(bad)}")
    for b in bad:
        print("  !! " + b)

    # skipped steps
    sk = []
    for f, text in alltext.items():
        for i, line in enumerate(text.splitlines(), 1):
            for ph in SKIP:
                if ph in line:
                    sk.append(f"{os.path.basename(f)}:{i} «{ph}»")
    hard += len(sk)
    print(f"== step-skipping phrases: {len(sk)}")
    for b in sk:
        print("  !! " + b)
    print(f"check_teaching: {hard} hard failure(s)")
    return hard


def main() -> int:
    for s in (sys.stdout,):
        try:
            s.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    if len(sys.argv) > 1:
        return 1 if run_chapter(sys.argv[1]) else 0

    # Book-wide inclusion is "has section files on disk", NOT "status is not
    # planned". Status only changes at MERGE, so the chapters being written
    # right now are all `planned` and a status rule silently skips exactly the
    # work that needs auditing: the first book-wide run here reported
    # "31 chapters" while Chapters 32-35 were being written.
    import booklib
    outline = booklib.load_outline()
    chapters = [int(ch["n"]) for ch in booklib.chapters(outline)]
    totals = {}
    for n in chapters:
        if not glob.glob(os.path.join(ROOT, "chapters", f"{n:02d}",
                                      f"_{n:02d}-*.qmd")):
            continue
        print(f"\n########## chapter {n}")
        totals[n] = run_chapter(n)
    bad = {n: h for n, h in totals.items() if h}
    print(f"\n{len(totals)} chapter(s) audited: "
          f"{sum(totals.values())} hard failure(s) in {len(bad)} chapter(s)")
    for n, h in sorted(bad.items()):
        print(f"  !! chapter {n}: {h}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
