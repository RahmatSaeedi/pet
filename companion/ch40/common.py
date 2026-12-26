"""Chapter 40 shared inputs and the snapshot readers.

Chapter 40 is a framework chapter. Its numbers come from two places:
  * teaching values in the register group ch40 (tag c, A-780 ...), read by name;
  * the book's OWN files, read as data: outline/chapters.yml (chapter status),
    data/register.d/*.yml (assumption ledger), the ledger text (U-ids),
    research/source-register.md (standards register) and the published
    hand-over files companion/ch*/expected/handover.json.
Those files grow while chapters are written, so every program prints the counts
it rests on and the date it read them (SNAPSHOT). Prose quotes such a count only
as 'a snapshot of <date>'. Nothing here is a statement about any real facility,
regulator or standard text. Third source since 2026-12-24: the wall between the
uptake room and the office, read from Chapters 34 and 35 (kv below)."""
from __future__ import annotations

import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import yaml  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402  (companion/ch40/model.py)

RETRIEVED = "2026-12-24"
MIN_DESC = 12  # letters or digits a snippet needs to count as a description
SNAPSHOT = RETRIEVED

# The book's own files keep growing while other chapters are written, so the
# counts they give drift within a day. The scans below are therefore FROZEN:
# companion/ch40/snapshot.json (written by snapshot.py) holds what they read on
# SNAPSHOT, and every program reads that file. Set CH40_LIVE=1 to read the live
# files instead. `fn.live()` always reads live (used by the consistency checks).
SNAP_FILE = os.path.join(HERE, "snapshot.json")
_SNAP: dict = {}


def _snap() -> dict:
    if not _SNAP and os.path.exists(SNAP_FILE) and not os.environ.get("CH40_LIVE"):
        with open(SNAP_FILE, encoding="utf-8") as fh:
            _SNAP.update(json.load(fh))
    return _SNAP


def frozen(enc=lambda x: x, dec=lambda x: x):
    def deco(fn):
        def wrapper(*args):
            s = _snap()
            if s and fn.__name__ in s:
                return dec(s[fn.__name__])
            return fn(*args)
        wrapper.live = fn
        wrapper.enc = enc
        wrapper.__name__ = fn.__name__
        wrapper.__doc__ = fn.__doc__
        return wrapper
    return deco


def p(*parts) -> str:
    return os.path.join(ROOT, *parts)


def read(path: str) -> str:
    with open(path, encoding="utf-8", errors="ignore") as fh:
        return fh.read()


@frozen(enc=lambda d: [[k, v] for k, v in d.items()],
        dec=lambda x: {int(k): v for k, v in x})
def chapters() -> dict:
    """{n: {status, pages, title_fa, part}} from outline/chapters.yml."""
    d = yaml.safe_load(read(p("outline", "chapters.yml")))
    out = {}
    for part in d["parts"]:
        for ch in part["chapters"]:
            out[ch["n"]] = {"status": ch.get("status", "planned"), "pages": ch.get("pages"),
                            "title_fa": ch.get("title_fa", ""), "part": part["roman"]}
    return out


@frozen(enc=sorted, dec=set)
def on_disk_chapters() -> set:
    """Chapters with section files on disk (D-948: a chapter being written has
    status 'planned' until the merge)."""
    out = set()
    for d in glob.glob(p("chapters", "[0-9][0-9]")):
        if glob.glob(os.path.join(d, "_*.qmd")):
            out.add(int(os.path.basename(d)))
    return out


@frozen()
def register_entries() -> list:
    """Every register entry of data/register.d/*.yml that carries a tag:
    {chapter, path, tag, ledger}. The group file name gives the chapter."""
    rows = []
    for f in sorted(glob.glob(p("data", "register.d", "ch*.yml"))):
        ch = int(re.search(r"ch(\d+)", os.path.basename(f)).group(1))
        d = yaml.safe_load(read(f)) or {}

        def walk(node, path):
            if isinstance(node, dict):
                if "value" in node and "tag" in node:
                    rows.append({"chapter": ch, "path": path, "tag": str(node["tag"]),
                                 "ledger": str(node.get("ledger", ""))})
                    return
                for k, v in node.items():
                    if k != "title_fa":
                        walk(v, path + "." + str(k) if path else str(k))
        walk(d, "")
    return rows


A_RE = re.compile(r"\bA-(\d{3})\b")
U_RE = re.compile(r"\bU-(\d{3})\b")


def ledger_a_ids() -> set:
    ids = set()
    for r in register_entries():
        for x in A_RE.findall(r["ledger"]):
            ids.add(int(x))
    return ids


def _ledger_texts() -> list:
    """The files that DECLARE unknowns: chapter u-files and hand-over comments,
    the register overlays and the project ledger. (Not the lessons: a lesson
    that mentions an id is not where the id is declared.)"""
    files = (glob.glob(p("chapters", "[0-9][0-9]", "_*-u-*.qmd"))
             + glob.glob(p("data", "register.d", "ch*.yml"))
             + [p("CLAUDE.md")])
    return [read(f) for f in files]


@frozen(enc=lambda d: {str(k): v for k, v in d.items()},
        dec=lambda x: {int(k): v for k, v in x.items()})
def u_descriptions() -> dict:
    """{id: [short description snippets]}. A snippet is the text after the id up
    to the next U-id, a semicolon-plus-id boundary, a blank line or 170 chars."""
    out: dict = {}
    for t in _ledger_texts():
        for mt in U_RE.finditer(t):
            uid = int(mt.group(1))
            tail = t[mt.end():mt.end() + 170]
            cut = re.search(r"\bU-\d{3}\b|\n\s*\n", tail)
            if cut:
                tail = tail[:cut.start()]
            tail = " ".join(tail.split())
            if tail:
                out.setdefault(uid, [])
                if tail not in out[uid] and len(out[uid]) < 6:
                    out[uid].append(tail)
            else:
                out.setdefault(uid, [])
    # An id counts as DECLARED only if some snippet carries a real description
    # (at least MIN_DESC letters or digits). This drops artefacts of the harvest:
    # the upper end of a block declaration ("U-071 ... U-080"), an id cut out of
    # the middle of an LTR span, a bare "(overflow".
    def real(snips):
        return any(sum(ch.isalnum() for ch in s) >= MIN_DESC for s in snips)
    return {k: v for k, v in out.items() if real(v)}


@frozen()
def register_rows() -> list:
    """Rows of research/source-register.md Part A tables:
    {id, title, body, edition, status, verified}."""
    rows = []
    for line in read(p("research", "source-register.md")).split("\n"):
        if not line.startswith("|") or line.count("|") < 9:
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells[0] in ("Designation", "---") or set(cells[0]) <= set("-: "):
            continue
        if len(cells) < 9:
            continue
        rows.append({"id": cells[0], "title": cells[1], "body": cells[2],
                     "edition": cells[3], "status": cells[4], "verified": cells[-1]})
    return rows


def handover(n: int) -> dict:
    f = p("companion", f"ch{n:02d}", "expected", "handover.json")
    if not os.path.exists(f):
        return {}
    with open(f, encoding="utf-8") as fh:
        return json.load(fh)


def kv(ch: int, prog: str, key: str) -> float:
    """One number out of companion/chNN/expected/<prog>.txt: the value behind the
    first line that starts with key (after leading blanks)."""
    for line in read(p("companion", f"ch{ch:02d}", "expected", prog + ".txt")).split("\n"):
        s = line.strip()
        if s.startswith(key) and " .." in s:
            return float(s.split(".. ")[-1].split()[0].replace(",", ""))
    raise KeyError((ch, prog, key))


def header(r: Report, what: str) -> None:
    r.line(f"{what}")
    r.line(f"snapshot read {SNAPSHOT} (files grow; counts are of that day)")


def reg(path: str):
    return data.reg("ch40." + path)


# ---- U-id classification (lessons i-ledger, i-close; WE 40-3) -------------
# A crude keyword classifier, in priority order. It reads the DESCRIPTION text
# that follows an id wherever the id is declared. It is a measuring stick with
# known limits (U-397): the sample hand-check is printed by we3_ledger.py.
CLASS_KEYS = [
    ("C", ["CLOSED", "closed", "closes", "بسته شد"]),
    ("R", ["not read", "unread", "not opened", "paid", "blocked", "snippet", "index only",
           "نخوانده", "خوانده نشده", "خوانده نشد", "not fetched", "unopened", "402", "403"]),
    ("J", ["jurisdiction", "regulator", "owner decides", "national", "حوزه قضایی", "نهاد نظارتی"]),
    ("G", ["no benchmark", "not published", "absent", "not specified", "no data", "no published",
           "unpublished", "not in the book", "not available", "no measured", "unknown",
           "not separated", "origin"]),
    ("D", ["detailed design", "vendor", "final design", "design data", "as-built",
           "طراحی تفصیلی", "فروشنده"]),
    ("V", ["unverified", "not verified", "no verified", "needs verification", "to be confirmed",
           "re-open", "recalled", "تأیید", "not confirmed", "unconfirmed"]),
    ("M", ["not modelled", "not modeled", "no boiling", "simplif", "not computed",
           "not included", "neglect", "approximat", "placeholder", "single value", "(c)", "outside", "fortuitous", "slightly"]),
]


def classify_u(descs: list) -> str:
    text = " ".join(descs)
    for cls, keys in CLASS_KEYS:
        if any(k in text for k in keys):
            return cls
    return "X"


def u_table() -> dict:
    """{id: (class, [snippets])} for every id declared in the ledger texts."""
    return {uid: (classify_u(d), d) for uid, d in u_descriptions().items()}
