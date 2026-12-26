#!/usr/bin/env python3
"""Audit: every cross-chapter hand-over key a chapter reads BY NAME must
exist in the chapter that publishes it.

    python tools/check_handover.py            # whole book
    python tools/check_handover.py 29         # reads made by one chapter

Why this exists (D-921, and three near-misses on 2026-12-02): a chapter
publishes `companion/chNN/expected/*.json` and later chapters read those keys
by name. If the producer renames a key, retags it, or builds the name from a
value that later changes, the consumer's read breaks with NO error anywhere
in the build -- the number simply goes missing or stale, and every later
chapter trusts it. Chapter 28 had keys generated from rounded computed values
and ledger ids (`saturation_50uA`, `after_foil_17.6to3MeV`), which would have
renamed silently; Chapter 29 read a key by name and divided by the enrichment
a second time because the basis was not stated in the key.

The rule this enforces, from D-921 as refined on 2026-12-02: a key name may
carry the parameters that DEFINE the quantity (a thick-target yield is
meaningless without its energy window, which is a stated assumption) but
never a value the chapter COMPUTED.

Exit status is 1 if any read cannot be resolved, so it can gate a merge.

It ALSO reports, non-fatally, whether every published key carries the six
fields D-929 requires (`value, unit, note, tag, source, retrieved`, with
`note`, `source` and `retrieved` non-empty and `tag` one of a/b/c/m per
D-936). That part is a REPORT, not a gate, on the `check_teaching` precedent:
a gate that turns several chapters red mid-fix-round gets switched off, and
the whole point is that it is read. `--strict` makes it fail, for the day the
book is clean. `unit` may be empty: several published keys are genuinely
dimensionless (a beam count, an enrichment, a ratio), and demanding a unit
there once produced a false finding against Chapter 28.

Why it is here and not in a reader review: on 2026-12-03 Part IV was found to
hold 200 of 346 keys (58 %) with no source and no retrieval date, and FOUR
different tag vocabularies, while this tool reported "0 unresolved" -- because
resolving a NAME says nothing about provenance (the same mistake as reading
"check_numbers: 0 flags" as a quality gate, D-924). The gap was visible only
in a generated audit file nobody had been asked to read.

Note what this still does NOT check: that the published value is right, that
it appears in the chapter's printed table (D-921(a)), that the printed tag
matches this JSON (D-933(c)), or that the consumer uses it on the correct
basis. Those need a reader reviewer.
"""
from __future__ import annotations

import glob
import io
import json
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# a quoted dotted name, 2-6 segments
LIT = re.compile(r"[\"']([A-Za-z_][\w\-]*(?:\.[\w\-]+){1,5})[\"']")
# things that are paths or module attributes, not hand-over keys
SKIP_EXT = re.compile(r"\.(py|json|txt|yml|yaml|csv|qmd|svg|pdf|bib|md)$")
SKIP_ROOT = {"homayoun", "companion", "os", "np", "plt", "mpl", "json", "re",
             "sys", "math", "pd", "scipy", "mpmath", "self"}


def clause_numbered(name):
    """A standard's designation, not a hand-over key: every segment after the
    first is purely numeric. ANS-6.4.3, ISO 9001.2, SSG-20.1, NUREG-6928.1.

    Chapter 40 audits standards currency per D-011 and holds
    `OLD = {"ANS-6.4.3": "withdrawn"}`, which this tool reported as an
    unresolved key name -- a cry-wolf false positive, and it would have
    blocked that chapter's merge. D-927 recorded that a gate which cries wolf
    gets ignored, which is how check_teaching's blind spot survived 24 merged
    chapters, so a false positive in a merge gate is a real defect.

    Measured before shipping, because a false NEGATIVE in a gate is worse
    than a false positive -- nobody learns it is there (D-956): of the 649
    keys published book-wide, this guard skips ZERO. A hand-over key names a
    quantity or a basis in its later segments (`gammaK.F-18`,
    `atten.mu_Pb_511keV_total`, `albedo.concrete.0p511MeV.alpha_cos_0p25`);
    a designation numbers clauses.
    """
    parts = name.split(".")
    return len(parts) > 1 and all(p.isdigit() for p in parts[1:])


def harvest(obj, out, depth=0):
    """Key names at the top level and one nesting level down.

    Hand-over files come in two shapes: flat {key: {value, unit, note}}, and
    grouped {"fluxes": {key: {...}}, "ratios": {...}} as Chapter 10 writes.
    A consumer reads the inner key in both cases, so collect both levels.
    """
    if not isinstance(obj, dict):
        return
    for k, v in obj.items():
        out.add(k)
        if depth < 2:
            harvest(v, out, depth + 1)


def published() -> dict:
    """chapter -> set of key names it publishes."""
    pub: dict[str, set] = {}
    pat = os.path.join(ROOT, "companion", "ch*", "expected", "*.json")
    for p in sorted(glob.glob(pat)):
        ch = p.replace("\\", "/").split("/")[-3]
        try:
            d = json.load(io.open(p, encoding="utf-8"))
        except Exception as exc:                       # stale or hand-edited
            print(f"  !! cannot read {p}: {exc}")
            continue
        names: set = set()
        harvest(d, names)
        pub.setdefault(ch, set()).update(names)
    return pub


SIX = ("value", "unit", "note", "tag", "source", "retrieved")
# non-empty is required of these three only (see the module docstring on unit)
MUST_FILL = ("note", "source", "retrieved")
TAGS = ("a", "b", "c", "m")


def records(obj, path="", depth=0):
    """(dotted path, record) for every leaf dict that publishes a `value`."""
    if not isinstance(obj, dict):
        return
    for k, v in obj.items():
        p = f"{path}.{k}" if path else str(k)
        if isinstance(v, dict) and "value" in v:
            yield p, v
        elif isinstance(v, dict) and depth < 3:
            yield from records(v, p, depth + 1)


def faults(rec: dict) -> list:
    """What is wrong with one record, named field by field (D-928)."""
    out = []
    for f in SIX:
        if f not in rec:
            out.append(f"no {f}")
        elif f in MUST_FILL and not str(rec[f]).strip():
            out.append(f"empty {f}")
    tag = str(rec.get("tag", "")).strip()
    if tag and tag not in TAGS:
        out.append(f"tag {tag!r} not in {'/'.join(TAGS)}")
    return out


# Every wording a producer in this book actually uses to declare its own
# looseness. "statistical error" was MISSING until 2026-12-04 and its
# absence produced a false clean: Chapter 33's ten buildup notes end
# "statistical error a few percent", Chapter 46 reads all ten, and this
# report listed none of them. Found by a reader reviewer, not by the tool.
# Add a term here rather than loosening one -- "a few percent" alone would
# match prose that declares nothing, and a gate that cries wolf gets
# ignored (D-927), which is how this tool's own blind spot survived.
# A cross-chapter read that does NOT go through handover.json: the
# consumer parses a sibling's printed expected/*.txt. Measured book-wide
# 2026-12-04: 76 cross-chapter reads in companion code, only 10 of them
# through a handover.json. A printed output carries no schema, no tag, no
# source and no note, so D-929's six fields cannot reach it and this
# tool -- cited as THE cross-chapter contract gate for 46 chapters --
# has never seen 66 of them (D-1018).
PRINTED_READ = re.compile(r"ch(\d{1,2})/expected/([A-Za-z0-9_.-]+)")
OWNER = re.compile(r"ch(\d{1,2})")


def printed_reads() -> tuple:
    """(reads, missing): every cross-chapter read of a printed output.

    A missing producer file is an ERROR -- decidable, and the live
    failure mode, because a producer that renames an output breaks its
    consumer with no other signal. The reads themselves are a REPORT:
    reading a sibling's printed output is weaker than reading its
    published keys, but forbidding it would force chapters to duplicate
    each other's models, which is worse (D-908).
    """
    reads, missing = [], []
    pat = os.path.join(ROOT, "companion", "ch*", "*.py")
    for path in sorted(glob.glob(pat)):
        norm = path.replace(chr(92), "/")
        who = OWNER.search(norm.split("/")[-2])
        if not who:
            continue
        own = who.group(1).lstrip("0")
        try:
            flat = io.open(path, encoding="utf-8",
                           errors="replace").read().replace(chr(92), "/")
        except OSError:
            continue
        for hit in PRINTED_READ.finditer(flat):
        
            prod, name = hit.group(1).lstrip("0"), hit.group(2).rstrip(".")
            if prod == own or name.endswith(".json"):
                continue
            reads.append((own, prod, name))
            ok = any(os.path.exists(os.path.join(
                ROOT, "companion", "ch" + p, "expected", name))
                for p in (prod.zfill(2), prod))
            if not ok and (prod, name) not in [(a, b) for a, b in missing]:
                missing.append((prod, name))
    return reads, missing

UNCERTAIN = re.compile(
    r"standard error|std ?error|uncertainty|truth of the generator|"
    r"one sigma|1 ?sigma|rel(?:ative)? sigma|true band|"
    r"statistical error|error bar",
    re.I)


def declared_uncertainty() -> dict:
    """key -> (chapter, note) for every published key whose OWN note says
    how uncertain it is.

    The mirror of the question this tool was built to ask. It resolves a
    consumed NAME, and its docstring has always said that whether the
    consumer uses the value on the right BASIS is invisible to it. This
    narrows that blind spot to the one case a tool CAN see: the producer
    wrote the looseness down, in the note the consumer opened, and the
    consumer took only the value.

    The case that built it: Chapter 47 reads `flood.level_100a_ML`, whose
    note reads "standard error 0.392 m; truth of the generator 7.058 m",
    and publishes a tank flotation factor of 1.0491 -- a 4.9 % margin that
    is gone at HALF that standard error, and at the producer's own stated
    generator truth the tank floats (0.9130). The chapter's sensitivity
    paragraph attributes the whole fragility to its own assumed grade and
    never mentions the se. That is D-932(g) -- a bound used in a teaching
    conclusion must carry its looseness -- reached from the CONSUMER's side,
    and it is D-935(b)'s test ("does the book already hold what you need?")
    answered in the producer's own note.

    A warning, never an error: the tool cannot tell whether the consumer
    discusses the uncertainty somewhere, only that the read happened.
    Measured when this was written: 18 of 778 published notes name an
    uncertainty, so the report stays short enough to be read every time --
    which is the whole difference between a gate and a nuisance.
    """
    out: dict[str, tuple] = {}
    pat = os.path.join(ROOT, "companion", "ch*", "expected", "*.json")
    for p in sorted(glob.glob(pat)):
        ch = p.replace("\\", "/").split("/")[-3]
        try:
            d = json.load(io.open(p, encoding="utf-8"))
        except Exception:                              # provenance() reports it
            continue
        for name, rec in records(d):
            note = str(rec.get("note", ""))
            if UNCERTAIN.search(note):
                out[name] = (ch, note)
    return out


def twins(recs: list) -> list:
    """Keys in ONE hand-over file whose values are bit-identical.

    D-942's method lesson applied one level down: the semantic key audit that
    found the Gamma triplication and the mu convention clash was a hand read
    of key lists ACROSS a Part. Ch 32's review-2 showed it is needed WITHIN a
    chapter too -- 50 keys that are 48 numbers, two `patient.*` pairs equal in
    the last bit, with honest notes saying so, which is why nothing caught it.

    Equality at full float precision, not closeness: two keys may legitimately
    be close, but equal to the last bit means one was computed and the other
    copied.
    """
    groups: dict = {}
    for k, r in recs:
        v = r.get("value")
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            continue
        # A basis subfield republishes an INPUT, so sharing one is correct by
        # design: three targets really do weigh 1000 mg each.
        if ".basis." in k:
            continue
        # A shared INPUT is a round number (1000.0, 20.0, 0.98, 9.0); a
        # duplicated COMPUTED result carries its full mantissa
        # (0.44724406374904396). Measured on the first run, the unfiltered
        # check was ~60 % shared inputs -- enrichments, beam currents,
        # irradiation hours -- which is the cry-wolf failure D-927 names, in
        # the gate written to answer D-942.
        digits = len(repr(float(v)).replace("-", "").replace(".", "")
                     .lstrip("0").rstrip("0"))
        if digits < 6:
            continue
        groups.setdefault(repr(float(v)), []).append(k)
    return [(v, ks) for v, ks in sorted(groups.items()) if len(ks) > 1]


def cross_twins() -> list:
    """Published keys in DIFFERENT chapters holding the same value.

    `twins` is intra-file by construction, so a chapter republishing
    another chapter's OWNED value under a new name is invisible to it.
    D-942 recorded the method lesson -- read the key lists across a Part
    -- but a 1,400-key book-wide read by hand is not repeatable.

    Proposed by Chapter 66's review-2, which found
    `rcm.failure_finding_interval_h` to be Chapter 38's
    `standby.test_interval_opt_h` to the last bit (1414.213562373095),
    with the chapter asserting in three reader-facing places that nothing
    was rewritten.

    CORPUS: handover.json ONLY, and that choice is the whole gate.
    Measured both ways (D-1072(c)): over every expected/*.json the check
    gives 79 groups and almost all are correct by design -- a valid.json
    legitimately holds one value twice as route A and route B of a check,
    and a consumer legitimately stores what it read by name
    (ch53/valid.json's `ch38_topt`). Over the published contract alone it
    gives THREE, all real: Ch 19/20/21 each publishing the channel
    velocity (two under the same key name), Ch 19 publishing h twice
    under two names with Ch 21 a third time, and the Ch 38/Ch 66 pair.
    Two of the three sit in MERGED Part III.

    LIMIT, which must travel with the result: the six-digit filter that
    removes the noise also hides a duplicated COUNT. Chapter 66's
    `spares.pool_stock_for_target` = 4 against Chapter 62's
    `count_for_target` = 4 is one significant digit, so this check could
    never have seen it. It catches a duplicated computed RESULT only, and
    D-942's semantic read of the NOTES stays necessary for the rest.
    """
    groups: dict = {}
    for p in sorted(glob.glob(os.path.join(
            ROOT, 'companion', 'ch*', 'expected', 'handover.json'))):
        ch = p.replace(chr(92), '/').split('/')[-3]
        try:
            d = json.load(io.open(p, encoding='utf-8'))
        except Exception:
            continue
        for k, r in records(d):
            v = r.get('value')
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                continue
            if '.basis.' in k:
                continue
            digits = len(repr(float(v)).replace('-', '').replace('.', '')
                         .lstrip('0').rstrip('0'))
            if digits < 6:
                continue
            groups.setdefault(repr(float(v)), []).append((ch, k))
    out = []
    for v, members in sorted(groups.items()):
        if len({c for c, _ in members}) > 1:
            out.append((v, sorted(members)))
    return out


def rounded_twins(recs: list) -> list:
    """Keys where a SHORT value is the printing-rounded form of a long one.

    `twins` requires bit-identical equality and at least six significant
    digits, and both choices were right for what it was built to catch
    (D-957). They leave one hole, and Ch 37's review-1 found it by hand:
    `bepu.nominal_peak_MW` = 148.5 against `ria.fast_1p50.peak_MW` =
    148.5011040476133. **The alias evades the gate twice over** -- the
    rounding destroys the mantissa so the exact grouping cannot match it,
    and the four-digit value is discarded by the shared-input filter
    before grouping even happens.

    That is worse than an ordinary duplicate, because the rounding is also
    a provenance loss: the alias publishes 4 significant figures where the
    producer holds 16, so a consumer resolving it silently gets a coarser
    number with no way to see that a better one exists under another name.

    The test is D-956's rounding-match rule, reused: round the longer value
    to the shorter one's precision and require exact agreement. Four
    significant figures minimum, because below that a round parameter
    (20.0, 0.98, 1000.0) matches far too much -- the cry-wolf failure
    D-927 names, and the reason `twins` carries its filter at all.

    **Measured over all 671 published numeric keys in the book before this
    shipped: 2 pairs, both the single Ch 37 alias, 0 false positives.**
    A gate that flags finished work is a bug in the gate until proven
    otherwise (D-963), so it was measured first and not after.
    """
    vals = []
    for k, r in recs:
        v = r.get("value")
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            continue
        if ".basis." in k:
            continue
        vals.append((k, float(v)))

    def sigfigs(x: float) -> int:
        s = repr(abs(x)).replace(".", "").lstrip("0").rstrip("0")
        return len(s) or 1

    out = []
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            k1, v1 = vals[i]
            k2, v2 = vals[j]
            if v1 == v2 or v1 == 0 or v2 == 0:
                continue          # bit-identical is twins() business
            n = min(sigfigs(v1), sigfigs(v2))
            if n < 4:
                continue
            if float("%.*g" % (n, v1)) == float("%.*g" % (n, v2)):
                lo, hi = (k1, k2) if sigfigs(v1) < sigfigs(v2) else (k2, k1)
                out.append((lo, hi, n))
    return out

def _reg_scalars(obj, out, pre=""):
    """Every scalar in a register tree, with the path that reached it."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reg_scalars(v, out, pre + "." + str(k) if pre else str(k))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _reg_scalars(v, out, "%s[%d]" % (pre, i))
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        out.setdefault(repr(float(obj)), []).append(pre)


def _words(s: str) -> set:
    """Name segments of 4+ letters. Splitting on "not a lowercase
    letter" covers dots, underscores, brackets, digits and hyphens at
    once, so this needs no backslash -- which matters, because a
    scripted write of an escape is how twelve LaTeX macros have been
    destroyed in this project (D-959)."""
    return {w for w in re.split(r"[^a-z]+", s.lower()) if len(w) >= 4}


def register_echoes(ch: str, recs: list) -> list:
    """Keys tagged «م» whose value is BIT-IDENTICAL to a value in their
    OWN chapter's register: a computed tag over a republished
    assumption, which is D-936(b)'s forbidden case.

    Asked for by four chapters' reviewers, who each found an instance by
    hand. Ch 59's `interlock.pfd_1oo1` = 0.001 equals the register's
    `p_channel` through `def pfd_1oo1(p): return p` -- the computation
    is the identity function.

    A REPORT, not a gate, and the measurement is why: the raw check
    gives 18 hits of which about two are real. It is printed for a human
    to read, exactly as `twins` is, because deciding whether a value was
    computed or republished needs the function read (D-957).

    NO six-significant-digit filter, deliberately. `twins` needs one
    because a SHARED INPUT is a round number -- but here a round number
    IS the signal: 0.001 has one digit. That filter would blind this
    check to the case it exists for.

    The discriminator is a shared NAME SEGMENT instead, measured at
    18 -> 9 hits: the false ones collide across unrelated quantities
    (6.0 MeV against a 6.0 m wall, a count against a chapter number),
    while a genuine republication is the same quantity. `value` is in
    every register path, so it cannot count."""
    path = os.path.join(ROOT, "data", "register.d", ch + ".yml")
    if not os.path.exists(path):
        return []
    reg: dict = {}
    try:
        _reg_scalars(yaml.safe_load(io.open(path, encoding="utf-8")), reg)
    except Exception:
        return []
    out = []
    for k, r in recs:
        v = r.get("value")
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            continue
        if str(r.get("tag", "")).strip() != "m" or ".basis." in k:
            continue
        where = reg.get(repr(float(v)))
        if not where:
            continue
        kw = _words(k)
        same = [w for w in where if kw & (_words(w) - {"value"})]
        if same:
            out.append((k, repr(float(v)), same[:2]))
    return out


def provenance(only: str | None, show: int = 8) -> int:
    """D-929/D-936 report. Returns the number of incomplete keys."""
    pat = os.path.join(ROOT, "companion", "ch*", "expected", "*.json")
    seen, bad_total, tags = 0, 0, {}
    rows, files = [], 0
    dup_rows = []
    echo_rows: list = []
    for p in sorted(glob.glob(pat)):
        ch = p.replace("\\", "/").split("/")[-3]
        if only and ch != only:
            continue
        try:
            d = json.load(io.open(p, encoding="utf-8"))
        except Exception:
            continue                      # already reported by published()
        recs = list(records(d))
        if not recs:
            continue                      # not a hand-over file
        files += 1
        bad = [(k, faults(r)) for k, r in recs]
        bad = [(k, f) for k, f in bad if f]
        seen += len(recs)
        bad_total += len(bad)
        for _, r in recs:
            t = str(r.get("tag", "")).strip() or "(none)"
            tags[t] = tags.get(t, 0) + 1
        rows.append((os.path.relpath(p, ROOT), len(recs), bad))
        tw = twins(recs)
        rt = rounded_twins(recs)
        for lo, hi, n in rt:
            tw.append((f"rounded to {n} sig figs", [lo, hi]))
        if tw:
            dup_rows.append((os.path.relpath(p, ROOT), tw))
        for k, v, where in register_echoes(ch, recs):
            echo_rows.append((ch, k, v, where))

    if echo_rows:
        print("\n== tag-«م» keys equal to their own register value "
              "(D-936(b); a REPORT -- read the function first)")
        for ch_, k, v, where in echo_rows:
            print("  %-6s %-44s = %-20s <- register %s"
                  % (ch_, k, v, where))

    print("\n== provenance of published keys (D-929 six fields, D-936 tags) "
          "-- REPORT, not a gate")
    if not files:
        print("  no hand-over file found"
              + (f" for {only}" if only else ""))
        return 0
    for rel, n, bad in rows:
        mark = "ok" if not bad else f"{len(bad)} incomplete"
        print(f"  {rel}: {n} key(s), {mark}")
        for k, f in bad[:show]:
            print(f"      {k}: {', '.join(f)}")
        if len(bad) > show:
            print(f"      ... and {len(bad) - show} more")
    order = sorted(tags.items(), key=lambda kv: (kv[0] == "(none)", kv[0]))
    print("  tags: " + ", ".join(f"{t}:{c}" for t, c in order))
    # D-942's semantic audit, within one chapter (Ch 32's
    # review-2, argument C). A report, not a gate: a deliberate
    # alias is legitimate, and a gate that cries wolf gets
    # ignored (D-927).
    if dup_rows:
        print("  !! keys in one file holding ONE value "
              "(bit-identical, or one the rounding of the other) "
              "-- is one a copy of the other? (D-942)")
        for rel, tw in dup_rows:
            for v, ks in tw:
                print(f"      {rel}: {v} <- {', '.join(ks)}")
    else:
        print("  no two keys in any one file share a value "
              "(D-942 semantic audit)")
    print(f"  coverage: {seen} published key(s) in {files} hand-over file(s); "
          f"{seen - bad_total} complete, {bad_total} incomplete")
    return bad_total


def main() -> int:
    only = None
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    strict = "--strict" in sys.argv[1:]
    if args:
        only = f"ch{int(args[0]):02d}"

    pub = published()
    owners: dict[str, list] = {}
    for ch, keys in pub.items():
        for k in keys:
            owners.setdefault(k, []).append(ch)

    print(f"hand-over names published: {len(owners)} "
          f"across {len(pub)} chapter(s)")

    resolved: dict[tuple, set] = {}
    unresolved: list = []
    for p in sorted(glob.glob(os.path.join(ROOT, "companion", "ch*", "*.py"))):
        ch = p.replace("\\", "/").split("/")[-2]
        if only and ch != only:
            continue
        src = io.open(p, encoding="utf-8", errors="replace").read()
        for m in LIT.finditer(src):
            s = m.group(1)
            if (SKIP_EXT.search(s) or s.split(".")[0] in SKIP_ROOT
                    or clause_numbered(s)):
                continue
            own = owners.get(s)
            if own:
                for o in own:
                    if o != ch:
                        resolved.setdefault((ch, o), set()).add(s)
            elif s.count(".") >= 2 and not re.search(r"[A-Z]{2,}$", s):
                # Not published anywhere. Usually a PREFIX the code appends to
                # or tests with startswith() -- "yield.Ni64.Cu-64.12to9MeV" +
                # ".per_proton", or "gas.C11.per" matching
                # "gas.C11.per_proton_full_stop". Match a bare prefix, not
                # only a dot-separated one: a gate that cries wolf gets
                # ignored, which is how check_teaching's blind spot survived
                # 24 merged chapters.
                prefix_of = [k for k in owners if k.startswith(s)]
                if not prefix_of:
                    line = src[:m.start()].count("\n") + 1
                    rel = os.path.relpath(p, ROOT)
                    unresolved.append((rel, line, s))

    print("\n== cross-chapter reads by name")
    if not resolved:
        print("  (none)")
    for (ch, o), keys in sorted(resolved.items()):
        print(f"  {ch} reads {o}: {len(keys)}")
        for k in sorted(keys):
            print(f"      {k}")

    loose = declared_uncertainty()
    flagged = [(ch, o, k, loose[k][1])
               for (ch, o), keys in sorted(resolved.items())
               for k in sorted(keys) if k in loose]
    reads, missing = printed_reads()
    pairs = sorted({(a, b) for a, b, _ in reads}, key=lambda t: (int(t[0]), int(t[1])))
    print("\n== cross-chapter reads of a PRINTED output, not of published keys")
    print(f"  {len(reads)} read(s) over {len(pairs)} chapter pair(s); "
          "these carry no tag, source or note, so the six-field schema "
          "does not reach them (D-1018)")
    for a, b in pairs:
        names = sorted({n for x, y, n in reads if (x, y) == (a, b)})
        print(f"  ch{a} <- ch{b}: " + ", ".join(names))
    for prod, name in missing:
        print(f"  ERROR missing producer output: ch{prod}/expected/{name}")

    print("\n== cross-chapter reads whose PRODUCER declares an uncertainty")
    if not flagged:
        print("  none")
    else:
        print("  (warning only -- confirm the CONSUMER's text carries the "
              "looseness, not just the value: D-932(g))")
    for ch, o, k, note in flagged:
        print(f"  {ch} reads {o} {k}")
        print(f"      {note[:160]}")

    print("\n== unresolved key-shaped names "
          "(not published, and not a prefix of a published key)")
    if not unresolved:
        print("  none")
    for rel, line, s in unresolved:
        print(f"  {rel}:{line}: {s}")

    incomplete = provenance(only)

    # D-1072(c): the same semantic audit ACROSS chapters. A report, not a
    # gate -- two chapters may legitimately print one quantity, and the
    # question is whether one of them OWNS it (D-942).
    # Name the files this tool is STRUCTURALLY blind to, rather than
    # letting them fail. Chapters 19, 20 and 21 predate the six-field
    # schema (D-929) and store a bare float per key, so records() yields
    # nothing for them and 89 published values sit outside the provenance
    # report, the duplicate report and this cross-chapter report alike.
    # That is how Ch 19 publishing ONE value under two names in ONE file
    # (h_W_m2K and provisional_h_W_m2K) went unflagged, and how the
    # channel velocity 3.064085485114426 came to be published by Ch 19,
    # Ch 20 and Ch 21 -- the first two under the IDENTICAL key name.
    # D-924: a coverage figure must name the blind spot, not just count.
    preschema = []
    for p in sorted(glob.glob(os.path.join(
            ROOT, 'companion', 'ch*', 'expected', 'handover.json'))):
        try:
            d = json.load(io.open(p, encoding='utf-8'))
        except Exception:
            continue
        if not list(records(d)) and isinstance(d, dict) and d:
            preschema.append((p.replace(chr(92), '/').split('/')[-3],
                              len(d)))
    if preschema:
        tot = sum(n for _, n in preschema)
        print('  NOT SEEN by any check in this tool: %d value(s) in %d'
              ' pre-six-field hand-over file(s) -- %s'
              % (tot, len(preschema),
                 ', '.join('%s:%d' % (c, n) for c, n in preschema)))

    xt = cross_twins()
    print("\n== published keys in DIFFERENT chapters holding one value "
          "(D-942 one-owner audit; handover.json only)")
    if not xt:
        print("  none")
    for v, members in xt:
        print(f"  {v}")
        for ch, k in members:
            print(f"      {ch:8s} {k}")

    print(f"\ncheck_handover: {len(unresolved)} unresolved name(s); "
          f"{incomplete} key(s) with incomplete provenance"
          + ("" if not incomplete or strict else " (reported, not fatal)"))
    if unresolved:
        return 1
    return 1 if (strict and incomplete) else 0


if __name__ == "__main__":
    sys.exit(main())
