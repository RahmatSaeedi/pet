#!/usr/bin/env python3
"""Audit: every number quoted in a chapter's prose inside an LTR span must
appear in one of the chapter's program outputs or in the data files.

    python tools/check_numbers.py 1

Prints the numbers it could not find, with file and line, for a manual
check (a few are legitimate: unit conversions, ranges quoted from a source,
inputs written in a data table). It is an audit aid, not a proof.

SCOPE WARNING (measured 2026-12-02): only numbers inside an LTR span are
audited. Numbers written in math ($...$ or $$...$$) are NOT, and across the
book that is 97.5 % of them (ch14: 3 audited against 6,396 in math). So a
"0" from this tool is NOT evidence that a chapter's numbers are traceable;
it only says the few in LTR spans are. The real gate is a reader reviewer
recomputing results by hand. Every run now prints its own coverage, and
`--math` lists the unmatched numbers found in math for a sampled check.
"""
from __future__ import annotations

import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPAN = re.compile(r"\[((?:[^\[\]]|\[[^\[\]]*\])*)\]\{\.ltr\}")
NUM = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?(?![\w.])")
# A value a program prints as 3.5232e-03 was invisible to NUM above: its
# (?![\w.]) lookahead cannot end the match before the `e`, so the
# mantissa never entered the known-value corpus -- while the same value
# written $3.5232\\times10^{-3}$ in a chapter IS harvested, and was
# therefore scored as untraceable. Chapters were penalised in proportion
# to how much e-notation their programs use (Ch 53 82 % -> 93 %, Ch 46
# 94 % -> 97 %). Found by reading this file, not by running it.
SCI = re.compile(r"(?<![\w.])(-?\d+(?:\.\d+)?)[eE]([+-]?\d+)(?![\w.])")
MATH = re.compile(r"\$\$?.*?\$\$?", re.S)

# A ledger id -- D-915, U-317, A-620 -- is an IDENTIFIER, not a quantity, and
# its digits are not meant to appear in any output or data file. Left in, they
# were the ENTIRE output of this tool for some chapters: Ch 32 reported 10
# flags and all ten were ledger ids, so 100 % of the signal was noise. At a
# coverage of 3-5 % (D-924) the usable signal is already thin; spending all of
# it on the project's own decision numbering removes what is left, and a gate
# that cries wolf gets ignored (D-927). Argued by Ch 32's review-2 and Ch 33's
# review-2 independently, each having hand-checked every flag in its chapter.
LEDGER_ID = re.compile(r"\b[DUA]-\d+\b")

# An IDENTIFIER's digits are not a quantity either, and the ledger ids above
# were only the loudest case (D-972). Measured inside `[...]{.ltr}` spans
# book-wide, the commonest digit-bearing tokens are NUCLIDE labels (Lu-177 80,
# Mo-99 51, Ga-68 38, Cu-64 36), DOCUMENT designations (TECDOC-233 150,
# TECDOC-643 136, TENDL-2019 106, TG-108 42, ANS-5.1 16), FACILITY names
# (BR-2 35, SFE-3 32, HS-1 30, SAFARI-1 25, LVR-15 15) and CROSS-REFERENCES
# (Chapter NN, Table N, Lesson N). None of their digits is meant to appear in
# a program output, so every one is guaranteed noise -- and at a coverage of
# 1-5 % (D-924, D-956) noise is nearly the whole signal.
#
# TWO patterns, not one, because the space-separated form cannot be matched
# structurally without a false NEGATIVE, and a false negative in a gate is
# worse than a false positive since nobody learns it is there (D-956):
#
#   HYPHENATED is structural and safe. A unit is never written `MW-611`, and
#   `1.2E-5` has no word boundary before the E, so scientific notation is
#   untouched.
#
#   SPACED is a NAMED LIST, deliberately, and this is where D-963's preference
#   for structure over a list does NOT transfer. The structural form
#   `[A-Z]{2,}\s+\d` would eat `MW 611.9`, `GW 3000` and `MBq 370` --
#   real quantities behind all-caps UNITS. No entry in the list is a unit.
IDENT_HYPHEN = re.compile(r"\b[A-Z][A-Za-z]{0,9}-\d+(?:\.\d+)*m?\b")
IDENT_SPACED = re.compile(
    r"\b(?:ISO|IEC|IEEE|ANSI|ANS|NEMA|ASTM|ASME|ICRP|ICRU|NCRP|CODATA"
    r"|NUREG|TECDOC|GSR|SSR|SSG|NSS|EPRI|TG|NU|HHS|RRS"
    r"|Table|Chapter|Lesson|Figure|Section|Part|Rev|Vol|No)"
    r"\.?\s+\d+(?:\.\d+)*\b")


ZERO_WIDTH = (chr(0x200B), chr(0x2060), chr(0xFEFF))


def strip_ids(text: str) -> str:
    """Blank every identifier's digits before the numbers are harvested.

    Also removes the zero-width BREAK idiom first. Chapter 39's idiom
    puts U+200B at each dot, slash and underscore of a long token so RTL
    prose can wrap it, and lint_chapter.py recommends it as the repair
    for an unbreakable Latin token. This tool matches printed numbers as
    STRINGS, so without this a number carrying the idiom can never match
    the value its own program printed, and it is counted untraceable.
    Measured at the fix: 28 of 28 numeric .ltr spans in ch67's validation
    table carry one, with 24 of the 28 values present in that chapter's
    expected/ once cleaned -- so the idiom was manufacturing a traceability
    gap that did not exist. ch64 (merged) and ch65 carry it too.

    U+200C and U+200D are Persian joiners, deliberate in prose, so they
    are NOT stripped.
    """
    for _zw in ZERO_WIDTH:
        text = text.replace(_zw, "")
    for pat in (LEDGER_ID, IDENT_HYPHEN, IDENT_SPACED):
        text = pat.sub(" ", text)
    return text


def result_shaped(n: str) -> bool:
    """Could this number in math be a computed RESULT, not structure?

    A raw count over every number inside `$...$` is dominated by the 2 in a
    denominator, the 4 in 4*pi*r^2, indices and exponents -- none of which
    belongs in an output file. Counting them as untraceable would make the
    math-layer figure alarming and meaningless, the mirror of the fault D-924
    exists to stop. A decimal point, or three or more significant digits,
    separates a claim about the world from the structure of an equation.
    """
    core = n.lstrip("-")
    if "." in core:
        return True
    return len(core.lstrip("0")) >= 3


def _rounds_to(printed: str, known_floats: list[float]) -> bool:
    """Does any known value round to this printed number at its own precision?

    The book rounds for print, so `0.5534` in prose against `0.55340` in the
    program's output is the same value, not an untraceable one. Both of
    Ch 33's reviewers hand-checked 19 such flags and found every one a tool
    artefact.

    Deliberately NOT prefix matching, which was the first thing that came to
    mind and is unsafe: `2` prefixes `2.4298`, so a genuinely wrong `2` would
    match and the flag would disappear. Rounding cannot do that -- a wrong
    `0.5` does not round-match 0.55340, because round(0.55340, 1) is 0.6.
    """
    if "." not in printed:
        return False
    try:
        value = float(printed)
    except ValueError:
        return False
    places = len(printed.split(".")[1])
    for k in known_floats:
        if round(k, places) == value:
            return True
    return False


def main() -> int:
    ch = f"{int(sys.argv[1]):02d}"
    corpus = ""
    for p in glob.glob(os.path.join(ROOT, "companion", f"ch{ch}", "expected", "*.txt")):
        corpus += open(p, encoding="utf-8").read() + "\n"
    for p in glob.glob(os.path.join(ROOT, "data", "**", "*.yml"), recursive=True):
        corpus += open(p, encoding="utf-8").read() + "\n"
    known = set(NUM.findall(corpus))
    # and the e-notation the plain pattern cannot reach: register both the
    # bare mantissa (what a chapter writes beside \\times10^{n}) and the
    # whole token, so the rounding test below sees the real value too.
    for _mant, _exp in SCI.findall(corpus):
        # Only a mantissa a chapter could plausibly print. Measured over
        # Ch 46, 52 and 53: mantissas longer than 8 significant digits
        # (the ENDF-style 0.40511340542057e+6 in data/nuclear.d) match
        # NOTHING, while admitting them nearly doubles the known set.
        if len(_mant.replace("-", "").replace(".", "").lstrip("0")) > 8:
            continue
        known.add(_mant)
        known.add(_mant + "e" + _exp)
    # Parsed once: the rounding test below needs numbers, not
    # strings, and re-parsing per flag would be O(flags x corpus).
    known_floats = []
    for s in known:
        try:
            known_floats.append(float(s))
        except ValueError:
            pass
    missing = 0
    for q in sorted(glob.glob(os.path.join(ROOT, "chapters", ch, "_*.qmd"))):
        if "-gen-" in q:
            continue
        for k, line in enumerate(open(q, encoding="utf-8"), 1):
            for span in SPAN.findall(line):
                for n in NUM.findall(strip_ids(span)):
                    if n in known or n.lstrip("-") in known:
                        continue
                    if _rounds_to(n, known_floats):
                        continue
                    print(f"{os.path.basename(q)}:{k}: {n}   [{span[:40]}]")
                    missing += 1
    # coverage: how many numbers this run actually looked at, against the
    # numbers in math that it cannot see. Without this, a 0 reads as a
    # clean bill of health for a chapter that keeps its numbers in math.
    seen = in_math = 0
    math_shaped = math_traced = 0
    math_missing = []
    for q in sorted(glob.glob(os.path.join(ROOT, "chapters", ch, "_*.qmd"))):
        if "-gen-" in q:
            continue
        text = open(q, encoding="utf-8").read()
        for span in SPAN.findall(text):
            seen += len(NUM.findall(strip_ids(span)))
        # Blank the LTR spans with EQUAL-LENGTH filler that keeps
        # newlines, so a match offset still maps to the right source line.
        # A plain SPAN.sub(" ", text) would shift every line number after
        # the first span (D-1050(f)).
        blanked = SPAN.sub(lambda m: re.sub(r"[^\n]", " ", m.group(0)),
                           text)
        for mm in MATH.finditer(blanked):
            blob = mm.group(0)
            ln = blanked.count("\n", 0, mm.start()) + 1
            for n in NUM.findall(strip_ids(blob)):
                in_math += 1
                traced = (n in known or n.lstrip("-") in known
                          or _rounds_to(n, known_floats))
                if result_shaped(n):
                    math_shaped += 1
                    if traced:
                        math_traced += 1
                if not traced:
                    math_missing.append((os.path.basename(q), ln, n))
    total = seen + in_math
    pct = 100.0 * seen / total if total else 0.0
    print(f"check_numbers: {missing} quoted number(s) not found in outputs or data")
    print(f"  coverage: {seen} of {total} numbers audited ({pct:.1f}%); "
          f"{in_math} in math are NOT audited by this tool")
    # D-954's second figure: the math layer MEASURED rather than
    # declared. Over result-shaped numbers only -- see
    # result_shaped() for why a bare `2` is excluded.
    if math_shaped:
        mpct = 100.0 * math_traced / math_shaped
        print(f"  math layer: {math_traced} of {math_shaped} result-shaped "
              f"numbers in math DO appear in program output or data "
              f"({mpct:.0f}%); the other {math_shaped - math_traced} appear "
              f"nowhere the tools can reach -- that is the real blind "
              f"spot, and a reader reviewer recomputing by hand is the "
              f"only check on it (D-954)")
    if pct < 50.0:
        print("  WARNING: most of this chapter's numbers are in math, so the "
              "count above is NOT evidence that they are traceable. A reader "
              "reviewer recomputing by hand is the real check.")
    if "--math" in sys.argv:
        # Cap PER FILE, never globally. math_missing is built in sorted
        # filename order, so a global cap of 200 dropped whatever sorted
        # last -- and in every part-end chapter that is the design-studio
        # section `_NN-zz-dsN.qmd`. Chapter 47 had 391 entries and
        # Chapter 56 had 443, so DS-VIII and DS-IX reported ZERO
        # untraceable numbers while 191 and 243 entries went unprinted.
        # DS-IX's writer audited its studio by hand after reading that
        # zero as a blind spot; it was a truncation (D-1050).
        by_file = {}
        for fn, ln, n in math_missing:
            by_file.setdefault(fn, []).append((ln, n))
        PER_FILE = 40
        print(f"  --math: {len(math_missing)} number(s) in math not found in "
              f"outputs or data, across {len(by_file)} file(s) (expect many "
              f"legitimate: exponents, equation constants, indices):")
        hidden = 0
        for fn in sorted(by_file):
            ns = by_file[fn]
            for ln, n in ns[:PER_FILE]:
                print(f"    {fn}:{ln}: {n}")
            if len(ns) > PER_FILE:
                hidden += len(ns) - PER_FILE
                print(f"    {fn}: ... and {len(ns) - PER_FILE} more "
                      f"in this file")
        if hidden:
            print(f"  --math: {hidden} entr(ies) above the per-file limit of "
                  f"{PER_FILE} were not listed, but EVERY FILE is "
                  f"represented, so no file is invisible")
    return 0


if __name__ == "__main__":
    sys.exit(main())
