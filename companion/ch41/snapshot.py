"""Write companion/ch41/snapshot.json: the LIVE reading of the book's own files on
the snapshot day. Run once; every other program then reads the frozen copy, so the
printed counts stay reproducible while sibling chapters keep growing (D-986(d): a
chapter that measures the book states the day and the basis of its measurement).

Three measurements:
  trace    - outline/coverage.yml (requirements) against the section labels of the
             chapters on disk (design) and the program output those sections include
             (verification), chapters 1-40 only (41-73 are not written yet).
  handover - the hand-over files (producers) against the key names the companion
             programs read (consumers), reusing tools/check_handover.py.
  reviews  - the defects the reader reviews of chapters 1-31 list as MUST FIX items,
             by the kind of file each item points at, against the size of those files.
"""
import glob
import io
import json
import os
import re
import sys
import collections

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import check_handover as ch  # noqa: E402

DATE = "2026-12-03"
MAXCH = 40


def rd(path):
    with io.open(path, encoding="utf-8", errors="replace") as fh:
        return fh.read()


# ---------------------------------------------------------------- trace
def trace():
    cov = yaml.safe_load(rd(os.path.join(ROOT, "outline", "coverage.yml")))["chapters"]
    anylab = set()
    labels = {}   # label -> (chapter, level, has_program_output)
    files = glob.glob(os.path.join(ROOT, "chapters", "[0-9][0-9]", "_*.qmd"))
    files += glob.glob(os.path.join(ROOT, "chapters", "[0-9][0-9]-*.qmd"))
    for f in files:
        t = rd(f)
        anylab |= set(re.findall(r"[{]#((?:sec|exm|tbl|eq|fig)-[^ }]+)", t))
        base = os.path.basename(f)
        n = int(base[1:3]) if base.startswith("_") else int(base[:2])
        parts = re.split(r"(?m)^(?=#{1,4} [^\n]*\{#sec-|::: \{#exm-)", t)
        for p in parts:
            mt = re.match(r"(#{1,4}) .*\{#(sec-[^ }]+)", p)
            if mt:
                labels[mt.group(2)] = (n, len(mt.group(1)), "companion/" in p and "expected" in p)
                continue
            me = re.match(r"::: \{#(exm-[^ }]+)", p)
            if me:
                labels[me.group(1)] = (n, 5, "companion/" in p and "expected" in p)
    out = {"by_kind": {}, "chapters": MAXCH}
    cited = collections.Counter()
    for n, items in cov.items():
        n = int(n)
        if n > MAXCH:
            continue
        for it in items:
            for s in it["sections"]:
                cited[s] += 1
    for kind in ("bullet", "example", "pattern", "audit"):
        its = [it for n, i in cov.items() if int(n) <= MAXCH for it in i if it["kind"] == kind]
        mapped = [it for it in its if it["sections"]]
        resolved = [it for it in mapped if all(s in labels for s in it["sections"])]
        withprog = [it for it in mapped if any(labels.get(s, (0, 0, False))[2] for s in it["sections"])]
        out["by_kind"][kind] = {"items": len(its), "mapped": len(mapped), "all_labels_resolve": len(resolved),
                                "with_program_section": len(withprog),
                                "sections_per_item": sum(len(it["sections"]) for it in its) / max(1, len(its))}
    lessons = [s for s, v in labels.items() if v[1] == 4 and v[0] <= MAXCH]
    out["lessons"] = len(lessons)
    out["lessons_uncited"] = sum(1 for s in lessons if s not in cited)
    out["lessons_uncited_by_chapter"] = {str(n): sum(1 for s in lessons if labels[s][0] == n and s not in cited)
                                         for n in range(1, MAXCH + 1)}
    out["lessons_by_chapter"] = {str(n): sum(1 for s in lessons if labels[s][0] == n) for n in range(1, MAXCH + 1)}
    allitems = sum(v["items"] for v in out["by_kind"].values())
    out["items_total_1_to_40"] = allitems
    out["items_total_book"] = sum(len(i) for i in cov.values())
    out["labels_scanned"] = len(labels)
    out["cited_labels_not_found"] = sum(1 for s in cited if s not in anylab)
    out["cited_labels_not_section"] = sum(1 for s in cited if s not in labels and s in anylab)
    out["cited_labels"] = len(cited)
    return out


# ------------------------------------------------------------- handover
def handover():
    pub = ch.published()
    keyset = {c: set(v) for c, v in pub.items()}
    owners = {}
    for c, ks in keyset.items():
        for k in ks:
            owners.setdefault(k, []).append(c)
    reads = collections.defaultdict(set)   # (consumer, producer) -> keys
    for p in sorted(glob.glob(os.path.join(ROOT, "companion", "ch*", "*.py"))):
        c = p.replace("\\", "/").split("/")[-2]
        src = rd(p)
        for mt in ch.LIT.finditer(src):
            s = mt.group(1)
            if ch.SKIP_EXT.search(s) or s.split(".")[0] in ch.SKIP_ROOT or ch.clause_numbered(s):
                continue
            for o in owners.get(s, []):
                if o != c:
                    reads[(c, o)].add(s)
    # records: leaf values with the six fields
    recs = {}
    for p in sorted(glob.glob(os.path.join(ROOT, "companion", "ch*", "expected", "handover.json"))):
        c = p.replace("\\", "/").split("/")[-3]
        d = json.loads(rd(p))
        recs[c] = {k: v for k, v in ch.records(d)}
    leaf = sum(len(v) for v in recs.values())
    consumed = set()
    for (c, o), ks in reads.items():
        consumed |= {(o, k) for k in ks}
    consumed_leaf = sum(1 for o, ks in recs.items() for k in ks if (o, k) in consumed)
    # bit-identical values across chapters (single-source-of-truth audit)
    byval = collections.defaultdict(list)
    for c, ks in recs.items():
        for k, v in ks.items():
            val = v.get("value")
            if isinstance(val, float) and len(repr(val)) >= 8 and abs(val) not in (0.0, 1.0):
                byval[repr(val)].append((c, k))
    cross = {v: l for v, l in byval.items() if len({c for c, _ in l}) > 1}
    tags = collections.Counter(str(v.get("tag", "")) for ks in recs.values() for v in ks.values())
    return {"producer_chapters": len(recs), "leaf_keys": leaf, "names_published": len(owners),
            "read_pairs": sorted([[c, o, len(k)] for (c, o), k in reads.items()]),
            "keys_read_by_another_chapter": consumed_leaf,
            "cross_chapter_equal_values": len(cross), "tags": dict(tags),
            "chapters_with_handover": sorted(recs)}


# -------------------------------------------------------------- reviews
KIND = {"a": "goals", "k": "derivations", "m": "examples", "n": "examples", "o": "examples",
        "u": "campus", "v": "tools", "w": "pitfalls_summary", "x": "exercises", "y": "references",
        "z": "scope", "gen": "generated"}
LATE = {"campus", "tools", "pitfalls_summary", "exercises", "references", "scope"}


def kind_of_file(stem_letter):
    if stem_letter in KIND:
        return KIND[stem_letter]
    if stem_letter and stem_letter[0] in "bcdefghij":
        return "theory"
    if stem_letter and stem_letter[0] == "w":
        return "pitfalls_summary"
    return "other"


def reviews():
    res = {"files_total": 0, "files_parsed": 0, "files_skipped": [], "chapters": {}, "kinds": {}, "unlocated": 0}
    kinds = collections.Counter()
    for f in sorted(glob.glob(os.path.join(ROOT, "outline", "plans", "ch??-review-[12].md"))):
        res["files_total"] += 1
        t = rd(f)
        n = int(os.path.basename(f)[2:4])
        mh = re.search(r"(?m)^#{2,3} (?:\d\. )?MUST FIX[^\n]*\n", t)
        if not mh:
            res["files_skipped"].append(os.path.basename(f))
            continue
        rest = t[mh.end():]
        me = re.search(r"(?m)^#{2,3} ", rest)
        body = rest[:me.start()] if me else rest
        items = re.split(r"(?m)^(?=\d+\. )", body)
        items = [i for i in items if re.match(r"\d+\. ", i)]
        if not items:
            res["files_skipped"].append(os.path.basename(f))
            continue
        res["files_parsed"] += 1
        ent = res["chapters"].setdefault(str(n), {"must": 0, "files": []})
        ent["must"] += len(items)
        ent["files"].append(os.path.basename(f))
        for it in items:
            mf = re.search(r"_" + "%02d" % n + r"-([a-z]+[0-9]*)[-.]", it)
            if mf:
                kinds[kind_of_file(re.match(r"[a-z]+", mf.group(1)).group(0) if mf.group(1) not in KIND else mf.group(1))] += 1
            elif "companion/" in it or "handover" in it or "expected" in it:
                kinds["code_and_data"] += 1
            else:
                res["unlocated"] += 1
    res["kinds"] = dict(kinds)
    # size of the chapter files by kind, for chapters that were parsed (current state)
    size = collections.Counter()
    for n in res["chapters"]:
        for f in glob.glob(os.path.join(ROOT, "chapters", "%02d" % int(n), "_*.qmd")):
            mf = re.match(r"_\d\d-([a-z]+[0-9]*)-", os.path.basename(f))
            if not mf:
                continue
            lt = re.match(r"[a-z]+", mf.group(1)).group(0)
            size[kind_of_file(mf.group(1) if mf.group(1) in KIND else lt)] += os.path.getsize(f)
    res["bytes_by_kind"] = dict(size)
    return res


def main():
    out = {"_date": DATE, "trace": trace(), "handover": handover(), "reviews": reviews()}
    with open(os.path.join(HERE, "snapshot.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1, sort_keys=True)
    print("snapshot written", len(json.dumps(out)), "bytes")
    print(json.dumps({k: out[k] for k in ("trace", "reviews")}, ensure_ascii=False, indent=1)[:3500])
    h = out["handover"]
    print({k: v for k, v in h.items() if k != "read_pairs"})


if __name__ == "__main__":
    main()
