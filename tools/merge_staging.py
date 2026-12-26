#!/usr/bin/env python3
"""Merge one parallel writer's staging files into the shared files.

    python tools/merge_staging.py 6          # chapter 6
    python tools/merge_staging.py 6 --dry    # report only

Reads outline/staging/chNN-{glossary.csv, coverage.yml, worked-examples.yml,
notation.md, claude-entry.md} (formats in outline/writer-brief.md) and:
glossary rows (skips duplicates by English or Persian form), coverage
mapping, worked-example rows (replace by id, insert new after the chapter's
last row), Appendix B (a new «نمادهای فصل N» section + conflict rows merged
by letter), the CLAUDE.md progress entry (before "### RESUME HERE"),
refs/chNN.bib in _quarto.yml, and status: verified in outline/chapters.yml.
Copy the shared files aside first -- into the SESSION SCRATCHPAD directory,
NEVER into the project tree. The author removed `_backup/` on 2026-12-03
and chose the scratchpad in its place (CLAUDE.md, author's decisions: "Do NOT
recreate `_backup/`"); this line used to name that path. A safety copy is
still made, it just lives outside the book.

Bullet notes in notation.md (new constants) are printed for a manual merge.
"""
from __future__ import annotations

import argparse
import csv
import io
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")


def rd(rel):
    return open(os.path.join(ROOT, rel), encoding="utf-8").read()


def wr(rel, text, dry):
    if not dry:
        with open(os.path.join(ROOT, rel), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)


def dump_yaml(rel, obj, dry):
    head = "".join(l for l in rd(rel).splitlines(True) if l.startswith("#"))
    buf = io.StringIO()
    yaml.safe_dump(obj, buf, allow_unicode=True, sort_keys=False, width=110)
    wr(rel, head + buf.getvalue(), dry)


def tables(md: str) -> list[list[str]]:
    """Pipe tables in a markdown text, as lists of body rows."""
    out, cur = [], None
    for line in md.splitlines():
        if line.startswith("|"):
            cur = cur if cur is not None else []
            cur.append(line.rstrip())
        else:
            if cur:
                out.append(cur)
            cur = None
    if cur:
        out.append(cur)
    return [t for t in out if len(t) >= 2]


def cells(row: str) -> list[str]:
    return [c.strip() for c in row.strip().strip("|").split("|")]


def main() -> int:
    for s in (sys.stdout, sys.stderr):
        try:
            s.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    n, dry = a.n, a.dry
    nn = f"{n:02d}"
    st = f"outline/staging/ch{nn}-"

    # glossary
    g = "glossary/terms-fa-en.csv"
    have = list(csv.reader(io.StringIO(rd(g))))
    en = {r[0].strip().lower() for r in have if r}
    fa = {r[1].strip() for r in have if len(r) > 1}
    new = [r for r in csv.reader(io.StringIO(rd(st + "glossary.csv"))) if r]
    if new and new[0][0] == "en":
        new = new[1:]
    # A row already in the glossary and a row that could not be PARSED are
    # not the same event, and listing them together hid two real losses:
    # ch44's «معیار دسترس‌پذیری» and «بودجهٔ ارتفاع قلاب» each carried an
    # unquoted comma in the English definition, so csv split the field, the
    # row was rejected, and the only signal was the word `bad:` sitting in a
    # list of four harmless duplicates (D-1003). Rejections get their own
    # line now, loudly, because a dropped row never reaches the reader.
    add, skip, bad = [], [], []
    for r in new:
        if len(r) != 5:
            bad.append(f"{r[0]} ({len(r)} fields, expected 5)")
        elif r[0].strip().lower() in en or r[1].strip() in fa:
            skip.append(r[0])
        else:
            add.append(r)
            en.add(r[0].strip().lower())
            fa.add(r[1].strip())
    print(f"glossary: +{len(add)}; already present {skip}")
    if bad:
        print(f"glossary: !! {len(bad)} ROW(S) REJECTED AND NOT ADDED -- "
              f"quote any field containing a comma: {bad}")
        # A real merge REFUSES, because a dropped row never reaches the
        # reader and the loss is silent and permanent: ch44's two terms were
        # gone from the glossary with every gate green (D-1003). A dry run
        # reports and continues, so the coordinator still sees the coverage
        # and worked-example halves of the report before fixing the CSV.
        #
        # This block sits ABOVE the write below deliberately, and the first
        # version of it did not: it was placed after `wr(g, ...)` with a
        # comment asserting nothing had been written yet, which was simply
        # false and would have left the glossary updated and every later
        # step -- coverage, examples, Appendix B, CLAUDE.md, status -- undone.
        # A refusal that half-commits is worse than the defect it guards.
        if not dry:
            raise SystemExit(
                "merge refused: fix the row(s) in %sglossary.csv first "
                "(quote any field containing a comma), then re-run. "
                "Nothing was written." % st)
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows(add)
    text = rd(g)
    wr(g, text + ("" if text.endswith("\n") else "\n") + buf.getvalue(), dry)

    # coverage
    c = "outline/coverage.yml"
    cov = yaml.safe_load(rd(c))
    m = yaml.safe_load(rd(st + "coverage.yml")) or {}
    items = cov["chapters"][n]
    ids = {it["id"] for it in items}
    for it in items:
        if it["id"] in m:
            it["sections"] = list(m[it["id"]])
    dump_yaml(c, cov, dry)
    print(f"coverage: {len(m)} mapped; unknown {[k for k in m if k not in ids]}; "
          f"unmapped {[it['id'] for it in items if not it.get('sections')]}")

    # worked examples
    w = "outline/worked-examples.yml"
    reg = yaml.safe_load(rd(w))
    ex = reg["examples"]
    rows = yaml.safe_load(rd(st + "worked-examples.yml")) or []
    rep = ins = 0
    for r in rows:
        idx = {e["id"]: i for i, e in enumerate(ex)}
        if r["id"] in idx:
            ex[idx[r["id"]]] = r
            rep += 1
        else:
            last = max((i for i, e in enumerate(ex) if e.get("chapter") == n),
                       default=max(i for i, e in enumerate(ex) if e.get("chapter", 0) < n))
            ex.insert(last + 1, r)
            ins += 1
    dump_yaml(w, reg, dry)
    print(f"worked examples: replaced {rep}, inserted {ins}")

    # Appendix B
    b = "appendices/B-symbols-units.qmd"
    s = rd(b)
    note = rd(st + "notation.md")
    tbs = tables(note)
    sym = next((t for t in tbs if cells(t[0])[:2] == ["نماد", "معنا"]), None)
    conf = next((t for t in tbs if cells(t[0])[0] == "حرف"), None)
    label = f"sec-app-b-ch{nn}"
    anchor = "## تعارض‌های حل‌شده {#sec-app-b-conflicts}"
    if sym and label not in s:
        body = [r for r in sym[2:] if r.startswith("|")]
        body = ["| " + " | ".join(cells(r)[:3]) + " |" for r in body]
        title = next(ch["title_fa"] for p in yaml.safe_load(rd("outline/chapters.yml"))["parts"]
                     for ch in p["chapters"] if ch["n"] == n)
        sec = (f"## نمادهای فصل {str(n).translate(FA)} — {title} {{#{label}}}\n\n"
               "| نماد | معنا | یکا |\n|---|---|---|\n" + "\n".join(body) +
               f"\n\n: نمادهای فصل {str(n).translate(FA)} {{#tbl-app-b-ch{nn}}}\n\n")
        assert s.count(anchor) == 1
        s = s.replace(anchor, sec + anchor)
        print(f"appendix B: section with {len(body)} symbols")
    if conf:
        cap = "\n\n: حرف‌هایی که در دو رشته به‌کار می‌روند"
        assert s.count(cap) == 1
        i = s.index(anchor)
        j = s.index(cap)
        block = s[i:j]
        added = 0
        for r in conf[2:]:
            letter, main_, second = (cells(r) + ["", "", ""])[:3]
            old = next((l for l in block.splitlines() if l.startswith(f"| {letter} |")), None)
            if old:
                if second and second not in old:
                    new_l = old.rstrip().rstrip("|").rstrip() + f"؛ {second} |"
                    block = block.replace(old, new_l)
                    added += 1
            else:
                block = block + "\n" + f"| {letter} | {main_} | {second} |"
                added += 1
        s = s[:i] + block + s[j:]
        print(f"appendix B: {added} conflict row(s) merged")
    bullets = [l for l in note.splitlines() if l.lstrip().startswith(("- ", "* "))]
    if bullets:
        print("appendix B: MANUAL notes:\n  " + "\n  ".join(bullets))
    wr(b, s, dry)

    # CLAUDE.md entry
    md = rd("CLAUDE.md")
    entry = rd(st + "claude-entry.md").strip()
    entry = re.sub(r"^### Chapter (\d+) — .*$",
                   lambda mm: f"### Chapter {int(mm.group(1))} — verified (agent; merged by coordinator)",
                   entry, count=1, flags=re.M)
    if not re.search(rf"^### Chapter 0?{n} — (?!v3 draft)", md, flags=re.M):
        md = md.replace("### RESUME HERE", entry + "\n\n### RESUME HERE", 1)
        wr("CLAUDE.md", md, dry)
        print("CLAUDE.md: entry added")

    # bibliography
    q = rd("_quarto.yml")
    bib = f"refs/ch{nn}.bib"
    if os.path.exists(os.path.join(ROOT, bib)) and bib not in q:
        prev = re.findall(r"^  - refs/ch\d\d\.bib$", q, flags=re.M)
        q = q.replace(prev[-1], prev[-1] + f"\n  - {bib}", 1)
        wr("_quarto.yml", q, dry)
        print(f"_quarto.yml: {bib} added")

    # status
    o = rd("outline/chapters.yml")
    mm = re.search(rf"\n  - n: {n}\n", o)
    j = o.index("status: ", mm.start())
    k = o.index("\n", j)
    wr("outline/chapters.yml", o[:j] + "status: verified" + o[k:], dry)
    print("status: verified" + (" (dry run)" if dry else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
