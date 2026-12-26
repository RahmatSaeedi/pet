#!/usr/bin/env python3
"""Find stale ABSENCE CLAIMS: sentences saying the book lacks what it now has.

    python tools/check_claims.py 35      # chapter 35
    python tools/check_claims.py         # every chapter that is not a stub

D-934 sweeps stale LITERALS, in both digit scripts and every re-rounded and
scientific form. This tool exists because Chapter 35's review-2 showed that a
chapter can pass D-934 perfectly and still mislead: it swept all four retired
literals plus thirteen variants in ASCII and Persian digits, found nothing
stale -- and five sentences still asserted an absence that no longer existed,
**with no digit changed**. A literal sweep is blind to those, and
`check_handover.py` is blind too: it resolves names that ARE published and
says nothing about a chapter claiming they are not.

So: grep the CLAIM, not the number.

Two kinds of finding:

  ERROR  a claim that names a chapter whose hand-over now publishes keys, e.g.
         «فصل‌های ۳۳ و ۳۴ هنوز عددی منتشر نکرده‌اند» while ch33 publishes 112
         keys and ch34 publishes 24. This one is decidable, so it is an error.
         Also a literal placeholder left in reader text: «(U-id باز)».

  warn   every other absence claim, listed for a human or an agent to re-read
         against today's overlays and sibling hand-overs. The tool cannot
         judge whether «نخوانده‌ایم» is still true -- it can only make sure
         nobody has to remember to look. The phrase set is closed and short,
         which is the whole reason this is cheap.

Why an END-OF-CHAPTER sweep and not a one-off: D-944 measured that in a
parallel writing wave "the book does not hold X" has a shelf life of HOURS.
Ch 35 wrote its claim at 09:30; Ch 34 published the numbers at 09:33.
"""
from __future__ import annotations

import argparse
import json
import datetime
import os
import re
import sys

import booklib

# A sentence end: full stop, Persian question mark, or Arabic full stop,
# followed by whitespace. Used to scope a publication claim to its own
# sentence instead of its whole paragraph.
SENTENCE_SPLIT = re.compile(r"(?<=[.؟۔])\s+")

# Claims that an absence is decidable from a sibling hand-over.
PUBLISH_CLAIM = re.compile(
    r"(?:فصل|فصل‌های)[^.؛\n]{0,60}?(?:هنوز|تاکنون)?[^.؛\n]{0,40}?"
    r"(?:منتشر نکرده|منتشر نشده|عددی ندارد|هنوز عددی)")

# Open absence claims a reader meets; each must be re-read at the end.
PHRASES = [
    "نخوانده‌ایم", "نخوانده شده", "خوانده نشده", "مقایسه نکرده", "مقایسه نشده",
    "منتشر نکرده", "منتشر نشده", "در دست نداریم", "نداریم", "موجود نیست",
    "داده نیازمند تأیید", "مورد باز", "جهتش را نمی‌گوییم", "نمی‌دانیم",
    "ندانسته‌ایم", "کتاب نمی‌داند",
]
# A placeholder that was never filled in. Decidable, so an error.
PLACEHOLDER = re.compile(r"\(\s*U-id\s+باز\s*\)|\(\s*مورد\s+باز\s*\)")
# «فصل ۳۴», «فصل‌های ۳۳ و ۳۴», «فصول ۳۳، ۳۴». The chapter word takes a ZWNJ
# plural suffix, so match the root and any suffix, then take the run of
# numbers that follows, which may be joined by «و» or a comma. Getting this
# wrong is not harmless: the first version matched only the singular and so
# reported «فصل‌های ۳۳ و ۳۴ که هنوز عددی منتشر نکرده‌اند» as "still true".
NUM = r"(?:[۰-۹]{1,2}|\d{1,2})"
CH_IN_CLAIM = re.compile(
    rf"فصل\S*\s*({NUM}(?:\s*(?:و|،|,)\s*{NUM})*)")
NUM_RE = re.compile(NUM)
FA_DIGITS = str.maketrans("۰۱۲۳۴۵۶۷۸۹", "0123456789")


# An absence claim with NO SCOPE. No tool can decide one -- nothing here
# knows WHICH quantity the sentence is about -- and neither can the writer,
# which is the whole finding rather than a limitation of the gate. A BOUNDED
# claim names the chapters it checked and a reader can follow it; an
# unbounded one asserts something about 73 chapters and 82 data files at
# once, and goes stale invisibly (D-944: a shelf life of hours).
#
# The case that built this: Chapter 46 published «هیچ فصل دیگری شار سریع را
# روی دیوار استخر منتشر نمی‌کند» while MERGED Chapter 24 held that exact
# quantity as a tag-(ب) datum with a two-step read source chain, a lesson
# output and a worked example. This tool held the sentence as an
# undecidable warning because its ERROR rule only looks at a named
# chapter's handover.json, and Ch 24 publishes no concrete key there.
#
# Reported as its own class, NEVER an error: the remedy is to name the
# scope, not to delete the sentence. Measured before shipping -- 30 sites
# book-wide across six phrase shapes, which is reviewable (D-1011 shipped
# its report at 18 of 778 on the same reasoning).
UNBOUNDED = re.compile("|".join(re.escape(s) for s in (
    "هیچ فصل دیگر", "هیچ فصلی", "هیچ‌جای این کتاب", "هیچ جای این کتاب",
    "این کتاب ندارد", "کتاب آن را ندارد")))


def unbounded(paths: list[str]) -> list[str]:
    """Every unscoped absence claim in reader prose, one line each.

    Uses booklib.prose_lines so a phrase inside code or math is not
    counted, the same corpus rule the rest of this tool applies.
    """
    out: list[str] = []
    for path in paths:
        if not os.path.exists(path):
            continue
        text = booklib.read(path)
        name = booklib.rel(path)
        for number, line in booklib.prose_lines(text):
            if UNBOUNDED.search(line):
                out.append(f"{name}:{number}: {line.strip()[:110]}")
    return out

MARKER = re.compile(
    r"<!--\s*claim.verified:\s*(\d{4}.\d{2}.\d{2})\s+vs\s+([^>]+?)\s*-->")


def verifications(text: str) -> dict:
    """line number -> (date, [files]) for every claim-verified marker.

    Read from the RAW text, not from `booklib.prose_lines`, which skips HTML
    comments entirely -- so a marker is invisible to the loop that needs it.
    """
    out = {}
    for number, line in enumerate(text.splitlines(), 1):
        m = MARKER.search(line)
        if m:
            files = [f.strip() for f in m.group(2).split(",") if f.strip()]
            out[number] = (m.group(1).replace("/", "-").replace(".", "-"),
                           files)
    return out


def still_verified(marks: dict, number: int) -> tuple[bool, str]:
    """Is the claim at this line covered by a marker that has not gone stale?

    Returns (covered, reason). A marker covers its own line and the next
    three. It goes stale when a file it names is NEWER than the date it was
    checked on, which is exactly D-944's shelf-life problem: in a parallel
    writing wave a datum can arrive hours after the absence was verified.
    """
    for off in range(0, 4):
        hit = marks.get(number - off)
        if not hit:
            continue
        date, files = hit
        for rel in files:
            full = os.path.join(booklib.ROOT, rel)
            if not os.path.exists(full):
                return False, f"marker names {rel}, which does not exist"
            stamp = datetime.date.fromtimestamp(os.path.getmtime(full))
            if stamp.isoformat() > date:
                return False, (f"verified {date} against {rel}, which changed "
                               f"{stamp.isoformat()} -- re-check")
        return True, ""
    return False, ""


def published_keys(chapter: int) -> int:
    """How many keys chapter NN's hand-over publishes right now."""
    total = 0
    base = os.path.join(booklib.ROOT, "companion", f"ch{chapter:02d}", "expected")
    if not os.path.isdir(base):
        return 0
    for name in os.listdir(base):
        if not name.endswith(".json"):
            continue
        try:
            with open(os.path.join(base, name), encoding="utf-8") as fh:
                doc = json.load(fh)
        except (OSError, ValueError):
            continue

        def count(obj) -> int:
            if isinstance(obj, dict):
                if "value" in obj and not isinstance(obj.get("value"), dict):
                    return 1
                return sum(count(v) for v in obj.values())
            return 0

        total += count(doc)
    return total


def scan(path: str) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    name = booklib.rel(path)
    text = booklib.read(path)
    marks = verifications(text)
    for number, line in booklib.prose_lines(text):
        where = f"{name}:{number}"
        if PLACEHOLDER.search(line):
            errors.append(f"{where}: unfilled placeholder in reader text: "
                          f"{PLACEHOLDER.search(line).group(0)}")
        if PUBLISH_CLAIM.search(line):
            # SENTENCE scope, not line scope. Markdown prose is one line per
            # PARAGRAPH, so a line-scoped pairing can marry an absence phrase
            # in one sentence to a chapter named in an unrelated one.
            #
            # Measured: `chapters/39/_39-c-source.qmd:7` is a 656-character
            # paragraph of five sentences. Sentence 3 says Ch 32 GIVES the
            # Ar-41 production rate; sentence 4 names Ch 37 and Ch 38;
            # sentence 5 says those chapters have not published yet, which is
            # TRUE. Line scope reported "claims a sibling publishes nothing,
            # but ch32 publishes 48 keys" -- pairing sentence 5's phrase with
            # sentence 3's chapter, and inverting the one sentence that says
            # the opposite of an absence.
            #
            # The stake is not noise: had that chapter "fixed" the error it
            # would have deleted a true statement or mis-attributed Ch 32.
            # An error introduced through the fix is the fault D-944 records
            # (D-916 in reverse), and D-963 rules that a false positive in a
            # merge gate is a real defect.
            #
            # The preceding sentence is included because Persian anaphora
            # carries the subject across one boundary -- «آن فصل‌ها اعدادشان
            # را منتشر نکرده‌اند» names its chapters in the sentence before.
            # Without it the tool reports a bare warning naming no chapter,
            # which is weaker than it can be.
            sents = SENTENCE_SPLIT.split(line)
            scope = []
            for i, s in enumerate(sents):
                if PUBLISH_CLAIM.search(s):
                    if i:
                        scope.append(sents[i - 1])
                    scope.append(s)
            probe = " ".join(scope) if scope else line
            named = [int(n.translate(FA_DIGITS))
                     for run in CH_IN_CLAIM.findall(probe)
                     for n in NUM_RE.findall(run)]
            seen_ch: list[int] = []
            for c in named:
                if c not in seen_ch:
                    seen_ch.append(c)
            live = [(c, published_keys(c)) for c in seen_ch if published_keys(c)]
            if live:
                detail = "، ".join(f"ch{c} publishes {n} key(s)" for c, n in live)
                errors.append(f"{where}: claims a sibling publishes nothing, but "
                              f"{detail}")
            else:
                ok, why = still_verified(marks, number)
                if not ok:
                    warnings.append(
                        f"{where}: publication claim, no sibling keys found "
                        + (why or "-- still true, re-read at the end"))
        for ph in PHRASES:
            if ph in line and not PLACEHOLDER.search(line):
                ok, why = still_verified(marks, number)
                if not ok:
                    warnings.append(
                        f"{where}: «{ph}» "
                        + (why or "-- re-read against today's "
                                  "overlays and sibling hand-overs"))
                break
    return errors, warnings


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("chapters", nargs="*", type=int)
    ap.add_argument("--all", action="store_true", help="print every warning")
    args = ap.parse_args()
    outline = booklib.load_outline()

    # Inclusion is "has source files on disk", NOT "status is not planned".
    # Status only changes at MERGE, so a chapter being written right now is
    # `planned` in the outline -- and a chapter being written is exactly the
    # one whose absence claims go stale (D-944: a shelf life of hours). The
    # first version of this tool used the status rule and so reported 0 errors
    # book-wide while Chapter 35 alone had 8. That is D-941's pattern inside
    # the tool written to fix D-941's pattern.
    targets: list[str] = []
    for ch in booklib.chapters(outline):
        n = int(ch["n"])
        if args.chapters:
            if n in args.chapters:
                targets += booklib.chapter_files(ch)
            continue
        files = booklib.chapter_files(ch)
        if any(os.path.exists(f) for f in files):
            targets += files

    errors, warnings = [], []
    for path in targets:
        if os.path.exists(path):
            e, w = scan(path)
            errors += e
            warnings += w

    for line in errors:
        print("ERROR  " + line)
    shown = warnings if args.all else warnings[:20]
    for line in shown:
        print("warn   " + line)
    if len(warnings) > len(shown):
        print(f"warn   ... and {len(warnings) - len(shown)} more (--all)")
    loose = unbounded(targets)
    print(f"\n== absence claims with NO SCOPE ({len(loose)})")
    if loose:
        print("   name the chapters you checked: an unbounded claim "
              "cannot be verified by a tool, a reader, or you")
    for line in loose:
        print("  " + line)
    print(f"\n{len(targets)} file(s): {len(errors)} error(s), "
          f"{len(warnings)} absence claim(s) to re-read, "
          f"{len(loose)} unscoped")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
