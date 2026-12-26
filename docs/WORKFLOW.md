# Writing a Persian technical book with this workflow: process and lessons

*[فارسی](WORKFLOW.fa.md)*

`docs/BUILD.md` explains the toolchain: how the PDF, website, EPUB and Kindle
editions are built and checked. This document explains how to **write** a large
book with it: the process that worked, the checks that caught real errors, and
the pitfalls met along the way.

It was written after the first full book made with this template (November 2026):
a Persian engineering textbook in 59 chapters, 10 parts and 24 appendices, planned
at about 5,300 pages and printed in 9 volumes. It has about 970 figures, 590
numbered tables, 3,300 worked examples and 10,000 exercises with answers, and a
tested Python companion with about 650 unit tests. The book was written by an author together with an AI
coding agent (Claude Code). The process suits a human team just as well, and the
agent-specific notes are in §7.


---

## 1. The process in one page

1. **Binding plan.** One Markdown plan file that lists every chapter, its topics
   and, if possible, a lettered blueprint per chapter (A, B, C …). The plan is the
   scope: nothing in it may be skipped silently.
2. **Outline.** `outline/chapters.yml` holds parts, chapters (number, slug,
   Persian title, page budget, prerequisites, `status`) and appendices.
   `python tools/gen_stubs.py` writes a stub per chapter, each opening with
   `# title {#sec-chNN}`, so any chapter can be cross-referenced from day one.
3. **Coverage matrix.** `outline/coverage.yml` maps every plan item (bullet,
   blueprint letter, named example, audit cell) to the section labels that cover
   it. `python tools/check_coverage.py` fails a `written`/`verified` chapter with
   an unmapped item, a label that does not exist, or a blueprint letter of the plan
   without an item (`plan:` in `coverage.yml`).
4. **Conventions first.** Glossary (`glossary/terms-fa-en.csv`), notation
   (`glossary/notation.md`), label rules (§3), figure style
   (`diagrams/_preamble.tex`) and a project `CLAUDE.md` (or `CONVENTIONS.md`) that
   records every decision. Fix them before chapter 1, not after chapter 30.
5. **Pilot chapters.** Write one or two chapters to the full standard, then stop
   for the author's review of register, depth, example and exercise density,
   figures and code style. Change the conventions now, while it is cheap.
6. **Part by part.** Write the chapters in order and verify each one (§2). At the
   end of each part, run a cumulative test of the part, build that part's volume
   and report to the author.
7. **One full build at the end.** `tools/build_all.py` is the publishing build:
   site, whole-book PDF, EPUB, Kindle and every check. It took 2.5 hours at 3,600
   pages and 6.2 hours at 5,600. While chapters remain to be written, build only the chapter
   (`tools/draft.py`) or the volume (`tools/build_volume.py`) being finished.
8. **Final consistency pass**, before that build (§5.3).

## 2. The per-chapter loop

This loop produced every verified chapter. Steps 2 and 7 matter most.

1. **Plan the chapter.** Write `outline/plans/chNN-plan.md`: re-read the plan
   item by item (in the first book a blueprint letter was noticed only during
   expansion), then list the lessons, figures, programs, notation, the
   deliverable and the exercise levels. **Plan the breadth up front.** The first
   drafts of most chapters came in at roughly 40–70 % of the page budget and
   needed two to twelve expansion rounds. A chapter planned with about 60 lessons
   and 100+ problems for 120 pages reached its budget in one pass.
2. **Read what exists before writing.** Grep the earlier chapters for the
   concepts, numbers and symbols you are about to use, and grep the glossary for
   every term. Several lessons duplicated an earlier chapter with different
   numbers, and one chapter's teaching value (a workforce of 250) contradicted an
   earlier one (450) until checked. A symbol was used for two things in one
   chapter, and a new formula would have clashed with a symbol in `notation.md`.
3. **Code and tests first.** Every number in the text comes from a program in the
   companion folder. Each program prints its result to `expected/<name>.txt`, with
   output lines of 78 columns or fewer and code lines of 79 or fewer. A unit test
   checks every formula against a hand calculation. Plot data is written to
   `diagrams/data/*.csv` by the same code.
4. **Figures.** `python tools/new_figure.py chNN-name`, draw, then
   `python tools/build_diagrams.py chNN-name`. Look at it with
   `tools/pdf_to_png.py` and check the RTL word order with `tools/fig_words.py`.
5. **Write the section files.** Use `chapters/NN/_NN-x-name.qmd`, one per
   lettered section group (`templates/long-chapter/`). Code and output are pulled
   from the tested files with `theme/include-code.lua`
   (`{.python include="…" start="# [start: k]" end="# [end: k]"}` and
   `{.text include="…/expected/x.txt"}`), so the book prints exactly what ran.
6. **Exercises and solutions.** For long chapters, generate them with a small
   script from (question, answer) lists, so numbering and the answer key cannot
   drift.
7. **Interpretation lines are computed, never remembered.** After every output,
   the "what this means" sentence is written by reading the printed numbers. This
   was the most frequent error of the whole book: some interpretation line was
   wrong in most chapters until checked against its output. Examples:
   "a fifth" written for 77 %, "near 90 %" for 82 %, "the export limit caps the
   gain" when it took 6 %, a guarantee "often missed" that never was, a branch
   called critical in "the rest" of the runs when another branch was (27 % vs
   8 %). Rule: every
   verdict (passes, dominates, cheapest, critical) must be a value or a comparison
   that appears in the output.
8. **Verify** (all must pass before `status: verified`):
   - `python tools/draft.py NN --to pdf`: the page count meets the budget.
   - `python tools/check_overflow.py`: 0 overflows.
   - Every `@ref` in the draft log exists somewhere in the book. Drafts show
     references to other chapters as `?@sec-…`; grep each label instead
     (`grep -rqF "#label" chapters/ appendices/`, without the closing brace,
     because figure labels carry attributes).
   - `python tools/lint_chapter.py NN`: 0 errors, 0 warnings.
   - `python tools/check_coverage.py NN`: all items covered.
   - Long quoted code lines: none over 79 columns.
   - "Missing character" in the render log: none (a glyph the font lacks
     disappears silently from the PDF).
   - The test suite passes.
9. **Close the chapter.** Set `status: verified` in the outline, run
   `gen_stubs.py`, and write the chapter's entry in the project's `CLAUDE.md`:
   page count, files, decisions taken, assumptions and unknowns with their ids,
   documents produced, terms added, and lessons. These entries are what let a
   later chapter (or a later session) reuse a number instead of re-deriving it.

10. **The coordinator's merge checklist.** These steps lived only in scattered rulings until they were collected here; each one is here because skipping it once shipped a defect.
    - **Five staging files must exist:** `outline/staging/chNN-{claude-entry.md, coverage.yml, glossary.csv, notation.md, worked-examples.yml}`.
    - `python tools/merge_staging.py --dry NN` first, then without `--dry`. The dry run prints the glossary, coverage, worked-example, Appendix B and `_quarto.yml` changes it will make; read them.
    - **Run `lint_chapter.py` with NO argument, not the per-chapter form.** Every writer runs `lint_chapter.py NN`; nobody ran it book-wide, and the first bare run found 32 errors in the generated appendices (D-941). Its widest form once still was not wide enough -- 35 appendix fragments holding every exercise answer were outside it (D-953).
    - **Regenerate the data appendices, then run the bare lint AGAIN:** `python tools/gen_data_appendices.py`. Appendices C, D, E and F are DERIVED files that no writer may touch and that `merge_staging.py` does not rebuild, so they go stale silently. They were once about twenty chapters behind: Appendix D, the register lookup a reader uses to resolve an A-id, was missing 122 labels' worth of entries (D-1057).
    - `check_coverage.py` · `check_claims.py` · `check_handover.py` · `check_figures.py` · `check_ledger_ids.py` · `pytest companion/tests -q`.
    - **Attribute any new book-wide error before reading it as a regression.** A parallel wave means the count includes chapters being written right now; `grep "^ERROR" | sed 's/:.*//' | sort | uniq -c` settles it in one command, and confirming the merged chapter separately with `lint_chapter.py NN` settles the rest (D-1027(b)).
    - **Before a whole PART merges, run the semantic key audit.** Dump every published key of the Part's chapters with its `note` and read the notes against each other. `check_handover`'s "0 unresolved names" is true and is not the question: the faults it cannot see are duplicates under DIFFERENT names -- three chapters each computing the same air-kerma-rate constant and agreeing in the seventh digit (D-942), and two chapters publishing lead's attenuation coefficient 7.8 % apart under near-identical descriptions, both correct (D-943).
    - **At DISPATCH, not at merge: assign a writer its ledger block by running `python tools/check_ledger_ids.py` and reading the block it DERIVES, never by grepping for unused ids.** Chapter N owns `A-(20(N-1)) .. A-(20N-1)` and `U-(10(N-1)) .. U-(10N-1)`; the shared overflow pools are `A-1660+` and `U-1050+`. **A free id is not an owned id.** Two writers were once given ranges that were disjoint from each other -- which hid the error -- and sat inside four other chapters' blocks, 29 ids out of block, due to collide as soon as those chapters were written (D-1058(b)). Renumbering after a merge is a cross-chapter edit (D-966), so this is cheap only before one.
    - **At DISPATCH: brief a part-end chapter WITHOUT its design studio, and commission the studio as a second pass once the Part's other chapters are verified.** D-004 puts the studio in the part-end chapter and D-016 says a studio starts only after the Part's others are verified; briefing a complete part-end chapter satisfies the first and breaks the second, which left one studio resolving interface rows against an unreviewed hand-over (D-1058(c)).
    - **Read a sample of any regenerated output, not just its error count.** A gate counts what it can parse; a rendering that is well-formed but means something different is invisible to it. A list of pairs once printed as six separate values with the lint reporting 0 errors, and two reader-facing defects in every built volume were found only by reading the build (D-939, D-1057(d)).

## 3. Conventions that paid off

- **Labels carry their chapter.** `sec-chNN-x-name`, `fig-chNN-name`,
  `tbl-chNN-name`, `eq-chNN-name`, `exm-chNN-name`, `exr-chNN-N`; appendices use
  `sec-app-x-…` and `exr-appx-N`. Lint finds duplicates book-wide, and the volume
  filter knows each label's chapter without an index.
- **A worked example has three parts:** «پرسش» (question), «پاسخ» (answer, with
  units, taken from the output) and «تفسیر» (interpretation: what the number
  changes, and its limits).
- **Every input carries a label:** measured, vendor, assumed, synthetic,
  illustrative or verified. A teaching value says it is one, and is entered in an
  assumptions ledger (`A-nnn`). Decisions get ids (`D-nnn`) and open questions
  get ids (`U-nnn`), so later chapters cite them.
- **One running example** (a fictional project) through the whole book, with a
  versioned data pack and SHA-256 checksums. A chapter cites the pack release it
  used. A changed value means a new release with the dependent results listed.
- **Glossary columns:** `en, fa, (variants…), notes, first_chapter`. Notes never
  contain a comma (use `;`): one comma shifted a row's columns and broke the
  generated glossary appendix.
- **Specialist boundaries** stated in a callout where the reader could be tempted
  to act: no live-work procedures, licensed design, legal or tax conclusions, or
  universal fire prescriptions.
- **Country or legal content** (if any): every statement labelled
  «تأییدشده» (with source and access date), «وابسته به پروژه» or
  «نیازمندِ تأیید». Secondary sources are leads, not evidence. A pre-dated text
  whose current application is unknown is labelled "to confirm". The chapter
  carries a notice that local specialists must review it before publication.
- **Standards:** a register with nine fields (designation, title, body, edition
  with amendments, adoption/legal status, official source, discipline,
  applicability, date verified). Editions are checked in the publisher's
  catalogue, not from memory. In one check, 2 of 6 editions were wrong as first
  written, and one standard had been replaced months earlier. Never quote a
  standard's text. Grep the register before adding a row: three duplicate pairs
  had crept in.

## 4. Build scope and time

| Build | When | Time (first book) |
|---|---|---|
| `tools/draft.py NN --to pdf` | after every change to a chapter | minutes |
| `tools/build_volume.py N --to pdf` | at the end of a part | about 10 min for a volume of 500–1,000 pp |
| `tools/build_all.py` | once, before publishing | 2.5 h at 3,600 pp; 6.2 h at 5,600 pp |

- The whole-book render grows faster than the page count: at 5,600 pages it
  spent about 3 hours writing the LaTeX before the first LuaLaTeX pass, while nine
  volumes of the same text rendered in about 70 minutes together. Check work by
  volume; run the whole book once.
- **Never two renders at once** (draft, volume and full share `.quarto/`), and
  never run `gen_stubs.py` during a render.
- Run the terminology pass (§5.3) **before** the volume and full builds, or they
  will be out of date the moment they finish.
- `check_overflow.py` infers the text block from the most frequent line edges. On
  documents that are mostly code listings (a bibliography, a data appendix) it
  guesses wrong and reports hundreds of false overflows: pass `--block 83,529`
  (the book's block).
- A draft shows references into chapters that are not part of it as `?@sec-…`.
  That is expected; check them by grep (§2, step 8).

## 5. Language and terminology

### 5.1 While writing

- Look up every term in the glossary before using it
  (`grep -i "^term" glossary/terms-fa-en.csv`), not only at the end. Each
  chapter that skipped this drifted to a second word for an existing term
  («فلیکر» for «سوسو», «فیلتر» for «صافی», «رزونانس» for «تشدید»).
- Latin words, units with Latin letters, codes and identifiers go in
  `[…]{.ltr}` spans. Never put math or raw LaTeX inside a span: lint fails on
  both. Use Persian digits in prose, and Latin digits inside spans, math and code.
- Persian ی and ک, never Arabic ي and ك (lint checks). Use ZWNJ where Persian
  orthography needs it (`می‌شود`, `پیش‌بینی`).
- Watch for near-synonyms with different meanings. «ایمن» means safe (safety)
  and «امن» means secure. «تکرارپذیری» is repeatability and «بازتولیدپذیری» is
  reproducibility. «کمپینِ اندازه‌گیری» is a measurement campaign, while a crane
  or erection campaign was «کارزار». «روزِ بعد» is day-ahead; «روزِ پیش» reads as
  "the previous day".

### 5.2 Generated text

Exercise lists, glossary appendices and item sheets are generated by scripts.
A generator that stores Persian with `repr()` keeps the ZWNJ as `‌`, so a
plain-text find and replace of a word with a ZWNJ silently misses it. After every
scripted replacement, assert the number of replacements, regenerate, and grep the
output.

### 5.3 The final consistency pass

Before the final builds, scan the text against the glossary for pairs of forms
of one concept. The first book had, for example, «عدم‌قطعیت» about 350 times
beside the glossary's «عدمِ قطعیت». Then:

1. Back up `chapters/`, `appendices/`, `glossary/` and `diagrams/*.tex`.
2. Apply one scripted rule per pair, limited to the chapters where that sense is
   meant, and print the count per rule. A word can have another meaning
   elsewhere: «روزِ پیش‌بینی» must not become «روزِ بعد‌بینی», so use a regex
   that rejects a following letter or ZWNJ.
3. Update or drop the duplicate glossary rows and regenerate the glossary
   appendix.
4. Rebuild the figures whose `.tex` changed, then lint, test and run the final
   builds.

## 6. Pitfalls catalogue

### 6.1 RTL text in the PDF (LuaLaTeX + babel)

All of these are fixed in this template's `theme/`, so new books inherit the
fixes. They are listed so you recognise the symptoms.

| Symptom | Cause | Fix (in the template) |
|---|---|---|
| "Missing number" and the PDF render stops | an LTR span that starts with `+`, `-`, an en or em dash or a minus sign (`[+H03]{.ltr}`): `\babelsublr` reads a signed number | `theme/ltr.lua` opens such spans with `\babelsublr{{}` |
| `[4 Ω]{.ltr}` prints as "4 " | Vazirmatn has no Ω and no arrows | glyph fallback to Latin Modern in `theme/preamble.tex` |
| 78-column program output wraps in the PDF | `Scale=MatchLowercase` enlarges the mono font by about 22 % | code at `\scriptsize` in `theme/preamble.tex` |
| a document without highlighted code fails to compile | `\RecustomVerbatimEnvironment{Highlighting}` with no Highlighting defined | guarded with `\ifcsname` in `theme/preamble.tex` |
| lines a few points too long beside unbreakable LTR islands | justified Persian prose with long Latin spans | `\emergencystretch=3em` |
| ToC page numbers past the margin once the book passes 999 pages | page-number box too narrow | `pagenumberwidth=2.5em` in `theme/preamble.tex` |
| the first heading of an included file prints as plain text | a UTF-8 byte-order mark at the start of the file | lint reports it; save without BOM |
| an inline formula breaks across RTL lines inside a list item | long inline math (more than about 60 characters) | use display math; split long display equations with `aligned`, one relation per line |

### 6.2 Quarto

- `quarto render --to pdf` on the whole book empties `_book/` (BUILD.md §7).
  Use `tools/draft.py` for one chapter.
- `include-code.lua` takes `start=`/`end=` (marker lines, which are themselves
  not printed) or `function=`. Attributes it does not know (`start-after=`,
  `end-before=`) are **ignored**, and the listing then prints the WHOLE file. Look
  at the first render of every new include.
- A link to a `.qmd` file breaks the EPUB; use `@sec-…` (lint checks).
- Figures: either the pair of branches in the sample chapter
  (`../diagrams/x.svg` for html/epub, `../diagrams/x.pdf` for the PDF), or a
  single include from the project root (`![…](/diagrams/x.svg){#fig-…}`). The
  first book used the single form from chapter 20 on, and the vector figure
  appeared correctly in the PDF, site and EPUB. Lint accepts both.

### 6.3 Figures (TikZ and pgfplots)

These are also listed at the top of `diagrams/_preamble.tex`.

- Keep the whole `tikzpicture` inside `\babelsublr{…}`. The preamble's
  `\NodeRTL` makes each node's text RTL again. Without it, a Persian sentence
  containing a Latin word came out with its parts in the wrong order. Check the
  order with `tools/fig_words.py`, never by eye.
- A style may not be named after a TikZ key (`z`, `cm`, `out`: "requires a
  value"), and a node name may not contain a dot (`g-1.3` reads as an anchor).
- Put the colour keys after a style (`[blk, draw=c1]`); a style placed after
  the colour overrides it.
- A TikZ `\newcommand` declared with `[2]` arguments but called with one
  swallows the next command.
- pgfplots draws all markers after all paths: use `clip marker paths=true` when
  lines must lie on top. Inside an axis, `\foreach` needs
  `\pgfplotsinvokeforeach`.
- A `\fill` inside an axis covers the bars, and `set layers` or `pgfonlayer`
  blanked the whole figure under `\babelsublr`. Draw a shaded band in a first,
  hidden axis (`hide axis`) of the same size.
- Overlapping horizontal bars (tornado charts) need `bar shift=0pt` on each
  series. Value labels on `xbar` need `nodes near coords` with `anchor=west`.
- A `%` in a CSV text field is a TeX comment and shifts the bars: keep text out
  of plot-data CSVs.
- Trim plot data to the axis range; use `\mathrm{dB}(\mathrm{A})` rather than
  `\text{dB(A)}`, whose brackets came out reversed. There is no `amssymb` in
  figures, so draw shapes. Flow diagrams run right to left.
- A "12 %" that looks like "% 12" in a PNG may still be in the right order: check
  glyph positions with PyMuPDF before changing anything.

### 6.4 Scripts, shells and files (Windows)

- **Backslashes in heredocs.** Bash heredocs (even quoted `<<'EOF'`) and some
  agent tools turned `\t`, `\n`, `\\` and `\,` into a TAB, a newline or a single
  backslash inside Python replacement strings. This damaged figure files, the
  notation file and a generated assessment more than once. Write any script that
  touches LaTeX or regexes to a file first, use `chr(92)` for a literal
  backslash, assert every replacement, and scan for control characters after a
  scripted edit.
- **The Windows console cannot print Persian.** A script that printed Persian
  crashed after its first write. Set `PYTHONIOENCODING=utf-8` or write to a file.
- **Look before writing a file.** A file-writing tool silently replaced an
  existing figure of the same name. It was recovered from history; now
  `test -e` comes before every new file.
- **Tests must not write outputs.** A test that called an output-writing
  function overwrote an `expected/` file that the book includes. Test pure
  helpers only.
- **Test a parser on every chapter before quoting its counts.** A capstone index
  that read each chapter's "deliverable" section missed chapter 1, whose label
  differed (`sec-ch01-c-deliverable`), and five open questions went uncounted
  until a test ran it on all chapters.
- **A checker must be tested on correct data first.** A tag pattern written too
  tightly flagged a real tag.
- `python -I` (isolated mode) cannot import user-site packages; run parsers of
  downloaded files from a scratch folder instead.
- **No version control?** Then copy the affected files aside before any bulk,
  in-place fixer runs.

### 6.5 Models and numbers

- When a model is reused for a new question, check every input that was tied to
  the old one. A debt sized on one site's energy was silently reused for two
  other sites; a minimum ratio below its own target gave it away.
- A shared configuration dict changed by a "stress case" leaked into later cases
  until each case restored its own copy (use `try/finally`).
- Read model output against physics and against the earlier chapters: a sign
  error in a ride-through model, a battery cycle five times too long, a
  frequency signal wandering past the battery's size, and a lesson that predicted
  a value an earlier chapter had already rejected were all caught this way.
- An honest negative result is a lesson. Keep it rather than tuning it away.

## 7. Agent-assisted writing (Claude Code)

- Keep the project's `CLAUDE.md` as the single memory: conventions, the
  per-chapter procedure, every chapter's entry (§2, step 9), the ledgers and
  the lessons. A long project spans many sessions and many context compactions;
  what is not in `CLAUDE.md` is lost.
- Record the author's decisions verbatim (depth, cadence, language, build
  scope, things never to mention) and re-read them on resuming.
- Use parallel research agents for source research (one per country or topic),
  and have each fact come back labelled with its source and access date. Spot
  check the most important ones yourself.
- Report at each part end in a few lines: what was verified, findings that
  changed earlier chapters, and what is next.
- Give a short status line during long runs, with an honest time estimate
  measured from the previous builds.

## 8. Checklist for a new book

1. Copy this template; set the title and author in `_quarto.yml`, the cover, and
   `AUTHOR_FILE_AS` in `tools/fix_epub.py` if a Latin sort name is wanted.
2. Write the plan, `outline/chapters.yml` (with `status`), `outline/coverage.yml`,
   the glossary, `notation.md` and the project `CLAUDE.md` (start from this
   template's `CLAUDE.md`).
3. Rename the colours in `diagrams/_preamble.tex` after your entities.
4. `python tools/gen_stubs.py`, then `python tools/draft.py 1 --to pdf`.
5. Pilot chapters, review with the author, then part by part with the loop of §2.
6. The consistency pass, then volumes and `tools/build_all.py`.
