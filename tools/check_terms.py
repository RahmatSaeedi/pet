#!/usr/bin/env python3
"""Find picture words that stand where a technical term belongs, and terms that faded.

    python -X utf8 tools/check_terms.py            # every chapter marked style: v5
    python -X utf8 tools/check_terms.py 6 [--all]  # one chapter; --all lists every line
    ... --against DIR    # also: terms used far less than in the old chapters/ folder

Rule: outline/readability-standard.md, section 4a. Word list: outline/picture-words.yml.
"KEY" = the word stands in a sentence that is read alone (heading, key idea, caption,
table, question, answer, summary): always replace it. "text" = elsewhere: keep it only as
a marked comparison where the term is introduced.

What it cannot do: it knows only the words in the list. A clean run does not prove that a
chapter is clear; only a reader (the language review) can say that.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KEY_BOX = ("ایده اصلی", "خودتان را بیازمایید", "پیش از ادامه")


def files(nn: str) -> list[str]:
    main = glob.glob(os.path.join(ROOT, "chapters", f"{nn}-*.qmd"))
    inc = re.findall(r"include /(chapters/\S+?\.qmd)", open(main[0], encoding="utf-8").read()) if main else []
    out = [os.path.join(ROOT, p) for p in inc]
    return [p for p in out if os.path.exists(p)]


def strip(line: str) -> str:
    """Reader text only: no math, link targets, attributes or comments."""
    line = re.sub(r"\$[^$]*\$", " ", line)
    line = re.sub(r"\]\([^)]*\)|\{[^}]*\}|<!--.*?-->|@[\w-]+", " ", line)
    return line


def rows(path: str, words: list[dict]):
    box = None
    name = os.path.basename(path)
    whole_key = bool(re.search(r"-(w2?|x)-", name))
    for n, raw in enumerate(open(path, encoding="utf-8"), 1):
        if raw.startswith(":::"):
            box = None if raw.strip() == ":::" else "?"
        if box and raw.startswith("## "):
            box = raw[3:].strip()
        key = (whole_key or raw.startswith(("#", "|", "![", ": "))
               or (box or "").startswith(KEY_BOX))
        text = strip(raw)
        for w in words:
            for m in re.finditer(rf"(?<![\u0600-\u06FF])(?:{w['word']})", text):
                near = text[max(0, m.start() - 45): m.end() + 45]
                if w.get("ok") and re.search(w["ok"], near):
                    continue
                yield key, name, n, m[0], w["term"], " ".join(near.split())


def faded(nn: str, old: str) -> list[tuple[str, int, float, int, float]]:
    new_t = "".join(strip(x) for p in files(nn) for x in open(p, encoding="utf-8"))
    olds = [p for p in glob.glob(os.path.join(old, nn, "*.qmd")) if "-gen-" not in p]
    old_t = "".join(strip(x) for p in olds for x in open(p, encoding="utf-8"))
    a, b = len(new_t.split()) / 1000, len(old_t.split()) / 1000
    terms = {r["fa"].strip() for r in csv.DictReader(
        open(os.path.join(ROOT, "glossary", "terms-fa-en.csv"), encoding="utf-8"))}
    out = []
    for t in terms:
        o = old_t.count(t)
        if len(t) > 3 and o >= 15:
            k = new_t.count(t)
            if k / a < 0.5 * o / b:
                out.append((t, o, o / b, k, k / a))
    return sorted(out, key=lambda r: r[4] / r[2])


def norm(t: str) -> str:
    """Spelling variants count as one: half-space = space, no ezafe marks."""
    return re.sub(r"[\u200c\s]+", " ", re.sub(r"[\u064b-\u0652\u0654]", "", t))


def lost(nn: str, old: str) -> list[tuple[str, str, int]]:
    """Glossary terms that belong to this chapter, stood in the old text and are gone."""
    new_t = norm(" ".join(strip(x) for p in files(nn) for x in open(p, encoding="utf-8")))
    olds = [p for p in glob.glob(os.path.join(old, nn, "*.qmd")) if "-gen-" not in p]
    old_t = norm(" ".join(strip(x) for p in olds for x in open(p, encoding="utf-8")))
    out = []
    for r in csv.DictReader(open(os.path.join(ROOT, "glossary", "terms-fa-en.csv"), encoding="utf-8")):
        if str(r["first_chapter"]).strip() != str(int(nn)):
            continue
        forms = [norm(f).strip() for f in re.split(r"[;؛/]| یا ", r["fa"]) if f.strip()]
        o = sum(old_t.count(f) for f in forms)
        if o and not any(f in new_t for f in forms):
            out.append((r["fa"], r["en"], o))
    return sorted(out, key=lambda r: -r[2])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("chapters", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--against")
    a = ap.parse_args()
    words = yaml.safe_load(open(os.path.join(ROOT, "outline", "picture-words.yml"), encoding="utf-8"))["words"]
    outline = yaml.safe_load(open(os.path.join(ROOT, "outline", "chapters.yml"), encoding="utf-8"))
    ns = [int(x) for x in a.chapters] or [c["n"] for p in outline["parts"] for c in p["chapters"]
                                         if c.get("style") == "v5"]
    total = 0
    for n in ns:
        nn = f"{n:02d}"
        rr = [r for p in files(nn) for r in rows(p, words)]
        keys = [r for r in rr if r[0]]
        total += len(keys)
        print(f"ch{nn}: {len(keys)} in key sentences, {len(rr) - len(keys)} in running text")
        for key, name, line, w, term, near in (rr if a.all else keys if a.chapters else []):
            print(f"  {'KEY ' if key else 'text'} {name}:{line}  «{w}» -> {term}\n        … {near} …")
        if a.against:
            gone = lost(nn, a.against)
            print(f"  terms of this chapter that are gone: {len(gone)}")
            for fa, en, o in gone:
                print(f"    gone: «{fa}» ({en}), {o} uses before")
            for t, o, ro, k, rk in faded(nn, a.against):
                print(f"  faded: «{t}» {o} uses ({ro:.1f}/1000 words) -> {k} ({rk:.1f}/1000)")
    print(f"check_terms: {total} picture word(s) in key sentences of {len(ns)} chapter(s). "
          "Known words only: a clean run does not replace the language review.")
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
