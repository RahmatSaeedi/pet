#!/usr/bin/env python3
"""Read-only checks of chapter sources: labels, references, RTL/LTR markup, figures, code.

    python tools/lint_chapter.py 6        # chapter 6 (main file + chapters/06/_*.qmd)
    python tools/lint_chapter.py          # every chapter that is not a stub, + appendices

ERRORS (exit 1)
  * a label defined twice anywhere in the book
  * @sec-/@fig-/@tbl-/@eq-/@exm-/@exr- reference to a label that is not defined
  * math wrapped in an LTR span  [$x$]{.ltr}            (breaks the PDF for some expressions)
  * raw LaTeX inside an LTR span [\\omega_0]{.ltr}
  * a space just inside inline-math dollars  $ x $      (Pandoc prints it as text)
  * Arabic yeh/kaf (ي ك) instead of Persian (ی ک)
  * a figure with only one of its two branch includes (html/svg and pdf), or no .tex
    source (a single root include ![..](/diagrams/x.svg) counts as complete)
  * a code include whose file does not exist
  * a link to a .qmd file (breaks the EPUB)
WARNINGS
  * Latin words in Persian prose outside an LTR span / math / code
"""
from __future__ import annotations

import argparse
import glob
import os
import re
import sys

import booklib

REF_RE = re.compile(r"(?<![\w/.-])@((?:sec|fig|tbl|eq|exm|exr|thm|def|lst)-[A-Za-z0-9_-]+)")
# One level of nested brackets is allowed inside a span, as in tracer names
# like [[18F]FDG]{.ltr} (Pandoc keeps the inner [18F] as text: no link follows).
LTR_SPAN_RE = re.compile(r"\[((?:[^\[\]]|\[[^\[\]]*\])*)\]\{\.ltr\}")
INLINE_CODE_RE = re.compile(r"`[^`\n]*`")
DISPLAY_MATH_RE = re.compile(r"\$\$.*?\$\$", re.S)
# Two accepted forms: a pair of branches (../diagrams/x.svg for html/epub and
# ../diagrams/x.pdf for the PDF), or one include from the project root
# (/diagrams/x.svg), which Quarto renders in every format.
FIG_RE = re.compile(r"!\[[^\]]*\]\((\.\./|/)diagrams/([A-Za-z0-9_.-]+)\.(svg|pdf)\)")
INCLUDE_RE = re.compile(r"include=\"([^\"]+)\"")
_ANCHOR_ONLY = None


def anchor_only():
    """sec- labels that stand on an empty span or an unnumbered heading: Quarto does not resolve @ references to them."""
    global _ANCHOR_ONLY
    if _ANCHOR_ONLY is None:
        heads, spans = set(), set()
        for path in booklib.all_source_files():
            text = open(path, encoding="utf-8").read()
            for lab, attrs in re.findall(r"^#+ .*\{#(sec-[\w-]+)([^}\n]*)\}", text, re.M):
                # a heading without a number has none to print: @ gives ?@ as well
                (spans if ".unnumbered" in attrs or re.search(r"(^|\s)-(\s|$)", attrs) else heads).add(lab)
            spans |= set(re.findall(r"\[\]\{#(sec-[\w-]+)", text))
        _ANCHOR_ONLY = spans - heads
    return _ANCHOR_ONLY


QMD_LINK_RE = re.compile(r"\]\([^)\s]*\.qmd[)#]")
# Word subscripts the house convention sets upright with \mathrm.
SUBSCRIPT_WORDS = ("th", "eff", "epi", "lin", "tot", "res", "fast")
BACKSLASH = chr(92)

LATIN_WORD_RE = re.compile(r"[A-Za-z][A-Za-z0-9+/.-]*[A-Za-z0-9]|[A-Za-z]{2,}")
ATTR_RE = re.compile(r"\{[^{}\n]*\}")
LINK_TARGET_RE = re.compile(r"\]\([^)]*\)")
SHORTCODE_RE = re.compile(r"\{\{<.*?>\}\}")
CITE_RE = re.compile(r"\[?-?@[A-Za-z0-9_:.-]+(?:[;,]\s*-?@[A-Za-z0-9_:.-]+)*\]?")
# A backslash macro of two or more letters: \\mathrm, \\alpha.
LATEX_MACRO_RE = re.compile(r"\\[a-zA-Z]{2,}")

# A DOUBLED backslash before a macro name INSIDE math reaches the
# reader as literal text: `3.25\\mathrm{mm}` prints "mathrmmm".
# Every other gate here is blind to it -- LATEX_MACRO_RE above looks
# only OUTSIDE math, no control character is produced, dollar parity
# stays even, and no digit changes, so a stale-literal sweep in either
# digit script cannot see it either (D-1054). But \\ IS a
# legitimate ROW SEPARATOR inside the environments listed below, and
# that context is the whole discriminator: of 11 raw hits book-wide, 9
# were row separators whose next entry happened to begin with a letter.
# So those environments are blanked before looking.
_BS = chr(92)
ROW_ENVS = (
    "pmatrix", "bmatrix", "vmatrix", "Vmatrix", "Bmatrix", "matrix",
    "smallmatrix", "cases", "aligned", "alignedat", "gathered",
    "array", "split", "subarray",
)
_ENVS = "|".join(ROW_ENVS)
ROW_ENV_RE = re.compile(
    re.escape(_BS) + r"begin[{](?:" + _ENVS + r")[*]?[}]"
    r".*?" + re.escape(_BS) + r"end[{](?:" + _ENVS + r")[*]?[}]",
    re.S)
DOUBLE_MACRO_RE = re.compile(re.escape(_BS + _BS) + r"([a-zA-Z]+)")


def strip_display_math(text: str) -> str:
    return DISPLAY_MATH_RE.sub(lambda m: "\n" * m.group(0).count("\n"), text)


# A citation key: alphanumerics plus internal punctuation, never ENDING in
# punctuation (Pandoc's own rule), so a key followed by a sentence period or a
# Persian comma is read correctly. Getting that wrong gives false positives:
# a first ad-hoc version of this check reported `pubchem_ch23.` as unresolved
# in a merged chapter because it had swallowed the trailing full stop, and the
# entry was there all along.
CITE_KEY_RE = re.compile(r"(?<![\w/@.-])@([A-Za-z][A-Za-z0-9_:.#$%&+?<>~/-]*)")
XREF_PREFIX = re.compile(r"^(?:sec|fig|tbl|eq|exm|exr|thm|def|lst)-")


def bib_keys() -> set[str]:
    """Every entry in the bibliographies `_quarto.yml` actually lists.

    Listed, not globbed: an entry in a `.bib` the build does not load is as
    missing as one that does not exist, so globbing would hide the fault this
    check exists to find.
    """
    import yaml

    path = os.path.join(booklib.ROOT, "_quarto.yml")
    try:
        with open(path, encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
    except (OSError, ValueError):
        return set()
    listed = cfg.get("bibliography") or []
    if isinstance(listed, str):
        listed = [listed]
    keys: set[str] = set()
    for rel in listed:
        full = os.path.join(booklib.ROOT, str(rel))
        if not os.path.exists(full):
            continue
        with open(full, encoding="utf-8", errors="replace") as fh:
            for m in re.finditer(r"@\w+\s*\{\s*([^,\s}]+)", fh.read()):
                keys.add(m.group(1))
    return keys


def bib_duplicates() -> tuple[list[str], list[str]]:
    """Citation keys defined by more than one bibliography.

    `bib_keys()` answers "is every key a chapter cites defined?" (D-950).
    This is the mirror question nobody was asking: **is any key defined
    TWICE?** Two listed `.bib` files holding one key is not a missing
    reference and nothing warns about it -- citeproc silently takes one,
    so which rendering a reader sees depends on the ORDER of the
    `bibliography:` list in `_quarto.yml` rather than on anybody's intent.
    That is D-942's semantic-duplicate pattern applied to references, and
    it is invisible to every other check in the project.

    Measured book-wide when this was written: 44 bibliographies, 328
    distinct keys, **exactly one** duplicate -- `currie1968` in both
    `refs/ch18.bib` (listed) and `refs/ch47.bib` (not yet listed), whose
    two entries differ in author, title, DOI and note. Harmless today
    because only one is loaded; it would have become a reader-facing
    inconsistency the moment Chapter 47 merged and its `.bib` was listed.

    Two severities, on D-948's decidable/undecidable line:
      * two or more LISTED bibliographies -> ERROR, because the build is
        already choosing arbitrarily;
      * a listed one plus an unlisted one -> warning, because that is the
        normal state of an unmerged chapter and the merge is what makes it
        real.
    """
    import yaml

    path = os.path.join(booklib.ROOT, "_quarto.yml")
    try:
        with open(path, encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
    except (OSError, ValueError):
        return [], []
    listed = cfg.get("bibliography") or []
    if isinstance(listed, str):
        listed = [listed]
    listed = {str(r).replace("\\", "/") for r in listed}

    where: dict[str, list[tuple[str, bool]]] = {}
    for full in sorted(glob.glob(os.path.join(booklib.ROOT, "refs", "*.bib"))):
        rel = os.path.relpath(full, booklib.ROOT).replace("\\", "/")
        with open(full, encoding="utf-8", errors="replace") as fh:
            for m in re.finditer(r"@\w+\s*\{\s*([^,\s}]+)", fh.read()):
                where.setdefault(m.group(1), []).append((rel, rel in listed))

    errs: list[str] = []
    warns: list[str] = []
    for key, rows in sorted(where.items()):
        if len(rows) < 2:
            continue
        live = [r for r, is_listed in rows if is_listed]
        names = ", ".join(r for r, _ in rows)
        if len(live) > 1:
            errs.append(f"_quarto.yml: citation @{key} is defined in "
                        f"{len(live)} LISTED bibliographies "
                        f"({', '.join(live)}); the build picks one by "
                        f"list order, so the rendered reference is "
                        f"arbitrary -- keep one entry")
        else:
            warns.append(f"refs: citation @{key} is defined in {names}; only "
                         f"{live[0] if live else 'none'} is listed, so this "
                         f"becomes an error when the other chapter merges")
    return errs, warns


def lint_file(path: str, defined: set[str],
              cites: set[str] | None = None) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    name = booklib.rel(path)
    with open(path, "rb") as fh:
        if fh.read(3) == b"\xef\xbb\xbf":
            # a byte-order mark hides the first line from Pandoc: an included file's
            # opening heading is then printed as plain text
            errors.append(f"{name}:1: UTF-8 byte-order mark at the start of the file")
    raw = booklib.read(path)
    text = strip_display_math(raw)
    figures: dict[str, set[str]] = {}

    in_ltr = False                    # inside a `::: {.ltr}` block (English text)
    for number, line in booklib.prose_lines(text):
        where = f"{name}:{number}"
        if line.strip().startswith("::: {.ltr}"):
            in_ltr = True
        elif in_ltr and line.strip() == ":::":
            in_ltr = False
        bare = INLINE_CODE_RE.sub("", line)
        # Pandoc reads «@eq-x [@source]» as one citation with a locator: the
        # source is then lost in print without a message (found in Ch 23, 2026).
        for m in re.finditer(r"@(?:sec|fig|tbl|eq|exm|exr)-[\w-]+ +\[@", bare):
            warnings.append(f"{where}: citation directly after a cross-reference vanishes "
                            f"in print, put it before the reference: {m.group(0)}")
        # «**@sec-x.** ۱. ...»: the digit after the link jumps in front of
        # the section number in print (Ch 28, 2026-12-23).
        if re.match(r"\*\*[^*@]{0,8}@sec-[\w-]+[^*]{0,3}\*\* ?\(?[۱1][.)]", line):
            warnings.append(f"{where}: answer number directly after a section "
                            "link prints before it; end the label with a "
                            "backslash and start the answer on a new line")
        if "ي" in bare or "ك" in bare:
            errors.append(f"{where}: Arabic yeh/kaf (ي ك); use Persian ی ک")
        # A control character reaching the page. CLAUDE.md mandates a scan
        # after any LaTeX-bearing edit, but everyone scans `chapters/` --
        # and Appendix G is GENERATED per chapter by its exercises.py, so it
        # is a chapter's output that nobody was scanning. Ch 32's review-1
        # found a literal TAB in `appendices/G/_G-ch32.qmd`, emitted by
        # `$a\to L$` written in a NON-RAW Python string: the generator's own
        # source holds the two characters backslash-t and scans clean, so the
        # tab exists only in the output. Checking the OUTPUT is therefore the
        # reliable layer -- a source-level "risky string" detector cannot tell
        # from one line whether the enclosing literal is raw, and two attempts
        # at one reported 34 and 227 false positives.
        for ch in line:
            if ord(ch) < 32 and ch != "\t":
                errors.append(f"{where}: control character "
                              f"U+{ord(ch):04X} in shipped text")
                break
        else:
            if "\t" in line:
                errors.append(f"{where}: literal TAB in shipped text; "
                              "a generator wrote \\t from a non-raw string")
        if QMD_LINK_RE.search(bare):
            errors.append(f"{where}: link to a .qmd file; use @sec-... instead")
        for inner in LTR_SPAN_RE.findall(bare):
            # Both of these checks stay STRICT. A literal dollar sign inside
            # an LTR span — the register's units are reactivity dollars and
            # currency — is written `&dollar;`, which needs neither a `$` nor
            # a backslash and so trips neither check. See the note on
            # `cell()` in tools/gen_data_appendices.py.
            if "$" in inner:
                errors.append(f"{where}: math inside an LTR span: [{inner}]{{.ltr}}")
            elif "\\" in inner:
                errors.append(f"{where}: raw LaTeX inside an LTR span: [{inner}]{{.ltr}}")
        math_spans = booklib.inline_math_spans(bare)
        for start, end in math_spans:
            inner = bare[start + 1:end - 1]
            if inner != inner.strip():
                errors.append(f"{where}: space just inside inline-math dollars: {bare[start:end]}")
            probe_math = ROW_ENV_RE.sub(
                lambda mm: " " * len(mm.group(0)), inner)
            for dm in DOUBLE_MACRO_RE.finditer(probe_math):
                errors.append(
                    f"{where}: doubled backslash before "
                    f"{dm.group(1)} inside math -- prints as literal "
                    f"text to the reader: {bare[start:end][:60]}")
        for label in REF_RE.findall(bare):
            if label not in defined:
                errors.append(f"{where}: reference to undefined label @{label}")
            elif label in anchor_only():
                errors.append(f"{where}: @{label} is only an anchor []{{#...}} or an unnumbered heading; "
                              "the build prints ?@. Refer to the section that holds it")
        # A citation with no bibliography entry prints as a broken reference,
        # and the ONLY signal is a `Citeproc: citation X not found` warning in
        # a render log thousands of lines long. That is the same shape as
        # D-940's stale-figure warning and D-941's unseen appendix errors, so
        # it belongs in a gate.
        if cites:
            for key in CITE_KEY_RE.findall(bare):
                key = key.rstrip(".,:;!?-")
                if key and not XREF_PREFIX.match(key) and key not in cites:
                    errors.append(f"{where}: citation @{key} is in no "
                                  f"bibliography listed in _quarto.yml")
        for prefix, base, ext in FIG_RE.findall(line):
            figures.setdefault(base, set()).update({"svg", "pdf"} if prefix == "/" else {ext})
        # Latin words left in Persian prose
        probe = bare
        for start, end in reversed(math_spans):
            probe = probe[:start] + probe[end:]
        probe = LTR_SPAN_RE.sub("", probe)
        probe = SHORTCODE_RE.sub("", probe)
        probe = LINK_TARGET_RE.sub("]", probe)
        probe = ATTR_RE.sub("", probe)
        probe = CITE_RE.sub("", probe)
        if in_ltr or probe.lstrip().startswith((":::", "<", "|--", "|:-")):
            continue
        # A LaTeX macro left in TEXT mode, outside math and outside an LTR
        # span. LuaLaTeX errors on `\mathrm` in text mode, and the usual cause
        # is a missing opening `$`: Ch 34's review-1 found three of them in
        # `appendices/G/_G-ch34.qmd:13`, where the generator dropped the `$`
        # and the line renders as a literal backslash-mathrm plus a stray
        # dollar in reader text.
        #
        # This replaces that review's proposed per-line `$`-parity check,
        # which was measured first: parity gives 66 line hits and 14 file
        # hits across merged chapters, because inline math may legally span a
        # line break and `appendices/A-glossary.qmd` legitimately holds one
        # literal `$` (the reactivity dollar of D-941). The macro test gives
        # SIX hits book-wide and every one is a real defect -- the difference
        # between a gate and a nuisance (D-927).
        for m in LATEX_MACRO_RE.finditer(probe):
            errors.append(f"{where}: LaTeX macro {m.group(0)} in text mode "
                          "(missing an opening $?)")
        latin = [w for w in LATIN_WORD_RE.findall(probe)]
        if latin:
            # Two different defects wear this one warning, and only one of
            # them can reach a reader. Measured book-wide: 2,232 warnings,
            # 4,138 Latin tokens, of which 4,077 are under 12 characters
            # («cm» 81 times, «ANL» 58, «NIST» 48) and bidi sets them
            # correctly. **4 tokens are >= 18 characters with no space**,
            # and that is the class that ran past the text block twice in
            # one day: a 40-character path in volume 5 and a 21-character
            # hand-over key in volume 8. A long Latin token in RTL prose
            # has no break opportunity, so it overflows instead of
            # wrapping -- and neither overflow was visible in a warning
            # list that scored it the same as «cm». Reported separately so
            # the four cannot hide among the 2,228; the repair is Ch 39's
            # idiom, an .ltr span with U+200B at each dot, slash and
            # underscore. Still a warning, not an error: all four are in
            # merged Ch 40 and volume 8 builds with 0 overflows.
            for tok in latin:
                if len(tok) >= 18:
                    warnings.append(
                        f"{where}: unbreakable Latin token ({len(tok)} chars) in RTL prose, an overflow risk: {tok}")
            warnings.append(f"{where}: Latin outside an LTR span: {' '.join(latin[:6])}")

    # House convention for a WORD subscript is _\mathrm{th}, not _{th}:
    # braces set the word in math italic, so `G_{th}` reads as G times t
    # times h. The book stands at _\mathrm{th} 920, _\mathrm{eff} 720,
    # _\mathrm{epi} 340, _\mathrm{tot} 251 -- and the 80 brace forms that
    # existed were in NINE files of five chapters, including the lesson
    # that DEFINES the thermal self-shielding factor while its own eight
    # consumer files wrote the other form. An error, not a warning,
    # because the book is now at zero: this can only fire on new text,
    # so it cannot cry wolf (D-927, D-990).
    for number, line in enumerate(raw.splitlines(), 1):
        for word in SUBSCRIPT_WORDS:
            if "_{" + word + "}" in line:
                errors.append(
                    f"{name}:{number}: word subscript _{{{word}}} sets"
                    f" the word in math italic; write"
                    f" _{BACKSLASH}mathrm{{{word}}}")

    for number, line in enumerate(raw.splitlines(), 1):
        for target in INCLUDE_RE.findall(line):
            if line.lstrip().startswith(("```", "~~~")) and not os.path.exists(
                    os.path.join(booklib.ROOT, target)):
                errors.append(f"{name}:{number}: code include not found: {target}")

    for base, exts in figures.items():
        if exts != {"svg", "pdf"}:
            errors.append(f"{name}: figure '{base}' needs both an .svg (html) and a .pdf include")
        if not os.path.exists(os.path.join(booklib.ROOT, "diagrams", base + ".tex")):
            errors.append(f"{name}: figure '{base}' has no diagrams/{base}.tex")
    return errors, warnings


def eol_errors() -> list[str]:
    """Byte-level: an artefact a program or a test reads must be LF-only,
    or identical content differs between platforms.

    Why BYTES, and why only these files. Every other check in this file
    reads in TEXT mode, so Python's universal newlines turn \r\n -- and a
    lone \r -- into \n before the check can see it. That is also why
    D-955's bare-CR sweep of the book found zero files: the translation
    happens before the sweep looks. So this check opens in binary and is
    scoped to the files a MACHINE reads: every companion/chNN/expected/*
    artefact and every data/ overlay, which is D-007's single source of
    truth.

    What it caught when it was written: chapters 37, 39 and 40 passed
    newline="\n" to open() and chapters 32, 33, 35 and 36 did not, so 18
    artefacts carried about 3,400 CRLF -- 1,176 of them in
    data/nuclear.d/ch33.yml -- while 751 tests, check_handover and the
    book-wide lint all reported clean. The convention existed in three
    chapters and was written down nowhere, which is D-987(c)'s shape.

    Hand-written .qmd files are deliberately NOT checked. 127 of them
    carry CRLF, pandoc normalises them, nothing compares them byte for
    byte, and rewriting 127 merged files for a cosmetic rule would be a
    bulk edit of finished chapters with no reader-visible gain."""
    # Name the file's class honestly. Only the first glob is generated; the
    # data/ files are the hand-authored single sources of truth of D-007, and
    # telling their reader that "its writer" needs fixing sent me hunting for
    # a generator that does not exist (D-1002). The advice itself still holds
    # for both: whatever wrote the CRLF was a script, and that is the bug.
    KIND = {"companion/ch*/expected/*": "a generated artefact",
            "data/*.yml": "an authored data file (D-007)",
            "data/*/*.yml": "an authored data file (D-007)"}
    out: list[str] = []
    for pat in ("companion/ch*/expected/*", "data/*.yml", "data/*/*.yml"):
        for path in sorted(glob.glob(os.path.join(booklib.ROOT, pat))):
            if not os.path.isfile(path):
                continue
            with open(path, "rb") as fh:
                crlf = fh.read().count(b"\r\n")
            if crlf:
                out.append(
                    f"{booklib.rel(path)}: {crlf} CRLF line ending(s) in "
                    f"{KIND[pat]}; whatever writes it needs "
                    "newline=\"\\n\"")
    return out

def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("chapters", nargs="*", type=int)
    ap.add_argument("--all-warnings", action="store_true", help="print every warning")
    args = ap.parse_args()
    outline = booklib.load_outline()

    # labels: book-wide, because references cross chapters
    defined: dict[str, str] = {}
    errors: list[str] = []
    for path in booklib.all_source_files(outline):
        for label, number in booklib.labels_in(path):
            here = f"{booklib.rel(path)}:{number}"
            if label in defined:
                errors.append(f"{here}: label {label} is already defined at {defined[label]}")
            else:
                defined[label] = here

    targets: list[str] = []
    for ch in booklib.chapters(outline):
        if args.chapters:
            if int(ch["n"]) in args.chapters:
                targets += booklib.chapter_files(ch)
        else:
            # Inclusion is "has source files on disk", NOT "status is not
            # planned". Status changes only at MERGE, so every chapter being
            # written is `planned` and the status rule silently skipped
            # exactly the work that needed linting. D-948(b) recorded this
            # for check_teaching and check_claims and noted that
            # lint_chapter's per-file checks "have never reached a chapter
            # in progress" -- and then left it unfixed here. The book-wide
            # run reported 0 errors while live Ch 33 held two.
            files = booklib.chapter_files(ch)
            if any(os.path.exists(f) for f in files):
                targets += files
    if not args.chapters:
        targets += [os.path.join(booklib.ROOT, "index.qmd")] + booklib.appendix_files(outline)
        # byte-level, book-wide only: see eol_errors' own note on why
        # every text-mode check in this file is blind to it
        errors += eol_errors()

    cites = bib_keys()
    warnings: list[str] = []
    if not args.chapters:
        # Book-wide only: a duplicate key is a property of the bibliography
        # SET, so asking it per chapter would report another chapter's
        # collision against whichever chapter happened to be linted.
        dup_e, dup_w = bib_duplicates()
        errors += dup_e
        warnings += dup_w
    for path in targets:
        if os.path.exists(path):
            e, w = lint_file(path, set(defined), cites)
            errors += e
            warnings += w

    for line in errors:
        print("ERROR  " + line)
    # The overflow-risk subset is hoisted and ALWAYS printed. Splitting a
    # 2,232-strong warning class into 4 that matter and 2,228 that do not
    # buys nothing if the 4 then sit behind a 25-line cap: they fall
    # wherever their chapter lands in the traversal, and the two overflows
    # that reached built volumes today were both of this class.
    risky = [w for w in warnings if "unbreakable Latin token" in w]
    rest = [w for w in warnings if w not in risky]
    for line in risky:
        print("WARN!  " + line)
    shown = rest if args.all_warnings else rest[:25]
    for line in shown:
        print("warn   " + line)
    if len(rest) > len(shown):
        print(f"warn   ... and {len(rest) - len(shown)} more (--all-warnings)")
    print(f"\n{len(targets)} file(s), {len(defined)} labels in the book: "
          f"{len(errors)} error(s), {len(warnings)} warning(s)"
          f", of which {len(risky)} overflow risk(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
