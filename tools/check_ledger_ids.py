#!/usr/bin/env python3
"""Audit the A-id and U-id spaces: collisions, block discipline, orphans.

    python tools/check_ledger_ids.py

D-911 gave U-ids a per-chapter block after DS-II ate Chapter 19's. D-966 gave
A-ids the same rule after Chapter 36 and DS-V both declared A-700. **Neither
decision built a gate**, so for forty chapters the only thing standing between
the book and a duplicated ledger id was each writer checking by hand -- and
A-ids are the keys Appendix D publishes, so a reader looking up a duplicated
id gets whichever row the generator emits last. That is false provenance
arriving through a numbering clash rather than a bad citation.

The blocks, as the decisions set them:

    A-ids   chapter N owns A-(20(N-1)) .. A-(20N-1)   <- CHECKED here
    U-ids   chapter N owns U-(10(N-1)) .. U-(10N-1)   <- NOT checked; see below
    U-900+  the shared U overflow pool, when a block fills
    A-1500+ the shared A overflow pool (D-1004: NOT 900+, which lies inside
            Chapter 46's own block, because an A-block is twice as wide)

**Only the A-id blocks are checked, and that asymmetry is deliberate.** A
`ledger:` key in a register overlay is a declaration and nothing else, so
ownership is unambiguous. A U-id is cited freely and correctly across the
book -- a chapter's open-items file is exactly where it should name the
sibling unknowns it depends on -- so declaration and reference cannot be told
apart by where the id appears. Measured: a first version that tried gave 63
false collisions and about 70 false out-of-block notes, every one a correct
citation. For U-ids this tool therefore reports only the shared pool, as an
allocator view. See `pool_taken` for the full reasoning.

Three findings, in descending severity:

  COLLISION  one id defined in two chapters' overlays. Decidable, and the
             fault D-966 exists to stop, so it is an error.

  OUT-OF-BLOCK  an id inside another chapter's block. Not a collision today,
             but it is how one becomes one: Chapter 36 had to start at A-701
             because DS-V already held A-700, and the next writer to fill its
             block from the bottom collides. Reported as an error with its
             owner named, so an exception has to be recorded deliberately
             rather than drifting in.

  pool       an id at 900+. Correct by design (D-911), listed so the shared
             pool has one place that shows who holds what -- which is what
             D-964(b) found missing when five writers were handed the same
             overflow start minutes after a studio took it.

Known and deliberate exception, recorded rather than renumbered: **Chapter 35
holds A-700, inside Chapter 36's block.** Renumbering a published id means a
cross-chapter edit of a merged chapter and a stale literal in both digit
scripts (D-934); the irregularity is cheaper than the fix. Listed in EXCEPT
below so the gate stays green and the exception stays visible.
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import booklib

A_ID = re.compile("ledger: *A-([0-9]+)")
U_ID = re.compile("U-([0-9]{3})")
# D-1004: the pool start is NOT shared between the two spaces, and holding it
# as one constant put the A-pool inside Chapter 46's own block. A chapter owns
# TEN U-ids, so 73 chapters end at U-729 and U-900 is safely past the end of
# the space; it owns TWENTY A-ids, so they run to A-1459 and A-900 is three
# quarters of the way INTO it. D-966 took "900+" from D-911 along with its
# safety, and the safety did not transfer. Re-derive a borrowed constant in
# its own units before writing it down.
POOL = {"A": 1500, "U": 900}

# (space, id, chapter) triples the gate accepts. Each needs a reason above.
EXCEPT = {("A", 700, 35)}

# A-900 ... A-919 were handed out from the OLD A-pool before D-1004 moved it
# to A-1500+, so by the current rule they sit inside Chapter 46's formula
# block and read as out-of-block. Their owners keep them, per D-966's own
# precedent that committed work keeps its ids and unstarted work moves:
# A-900 Chapter 39, A-901 DS-V in Chapter 35, A-902 ... A-919 DS-VII in
# Chapter 44. Chapter 46 was assigned an explicit A-1520 ... A-1539 instead.
EXCEPT |= {("A", 900, 39), ("A", 901, 35)}
EXCEPT |= {("A", n, 44) for n in range(902, 920)}

# Shared-pool U-ids the COORDINATOR has handed to a live writer that has
# not used them yet. A mention counts as taken (see pool_taken), and a
# range allocated in a brief is not a mention -- so without this the view
# offers the same ids twice, which is exactly D-964(b). Delete a row once
# the chapter merges: a stale reservation silently shrinks the pool.
# Coordinator reservations from the shared 900+ pool, held only while a
# writer might still need them. EMPTY is the correct steady state: a stale
# reservation silently shrinks the pool for every later chapter (D-994).
# Chapter 41 was the only holder and used U-400..U-406 from its own block,
# so these came back unused (D-996).
RESERVED = {}


def block(space: str, chapter: int) -> tuple[int, int]:
    """The id range chapter N owns, per D-911 (U) and D-966 (A)."""
    width = 20 if space == "A" else 10
    return width * (chapter - 1), width * chapter - 1


def overlays() -> dict:
    """chapter -> the A-ids its register overlay defines."""
    found: dict = {}
    base = os.path.join(booklib.ROOT, "data", "register.d")
    if not os.path.isdir(base):
        return found
    for name in sorted(os.listdir(base)):
        m = re.fullmatch("ch([0-9]{2}).yml", name)
        if not m:
            continue
        chapter = int(m.group(1))
        path = os.path.join(base, name)
        try:
            text = booklib.read(path)
        except OSError:
            continue
        for hit in A_ID.findall(text):
            found.setdefault(chapter, set()).add(int(hit))
    return found


def pool_taken() -> set:
    """Every U-id of the shared 900+ pool that appears ANYWHERE in the book.

    This is an ALLOCATOR view, not an ownership view, and the difference is
    the whole design. D-964(b) records the real failure: the coordinator
    quoted one overflow start to five writers at once and a studio took it
    minutes later. What a writer asking for an id needs is "which numbers are
    spoken for", and for that question **a mention is as good as a claim** --
    conservative in the only direction that matters.

    **Ownership of a U-id is deliberately NOT computed, because it cannot be.**
    The first version of this function guessed that a chapter's `u-homayoun`
    and `zz` files declare its own ids. Measured against the book, that gave
    **63 "collisions" and about 70 "out of block" notes, every single one a
    correct citation** -- Ch 37 citing Ch 22's U-210, U-216 and U-217, which
    D-914(b) explicitly requires; Ch 35 citing Ch 32's and Ch 34's; Ch 31
    citing all five of its producers'. A chapter's open-items file is exactly
    where it SHOULD name the sibling unknowns it depends on, so declaration
    and reference are indistinguishable by file location.

    So that half was deleted rather than shipped behind a warning: a gate that
    cries wolf gets ignored (D-927), and a false positive in a merge gate is a
    real defect (D-963). Caught by measuring before gating, which is the only
    reason it cost nothing. A-ids keep their block check because `ledger:`
    keys in a register overlay ARE a declaration and nothing else.
    """
    taken: set = set()
    for root in ("chapters", "companion", "data", "outline"):
        base = os.path.join(booklib.ROOT, root)
        if not os.path.isdir(base):
            continue
        for dirpath, dirnames, names in os.walk(base):
            dirnames[:] = [d for d in dirnames if d != "__pycache__"]
            for name in names:
                if not name.endswith((".qmd", ".py", ".yml", ".md", ".txt")):
                    continue
                try:
                    text = booklib.read(os.path.join(dirpath, name))
                except OSError:
                    continue
                taken |= {int(h) for h in U_ID.findall(text)
                          if int(h) >= POOL["U"]}
    return taken


def report(space: str, held: dict) -> tuple[list, list, list]:
    """Collisions, out-of-block ids and pool ids, in that order."""
    owner: dict = {}
    collisions, outside, pool = [], [], []
    for chapter in sorted(held):
        for num in sorted(held[chapter]):
            if num in owner and owner[num] != chapter:
                collisions.append(
                    f"{space}-{num:03d} defined in BOTH ch{owner[num]} and "
                    f"ch{chapter}")
            owner[num] = chapter
            if num >= POOL[space]:
                pool.append(f"{space}-{num:03d}  ch{chapter}  (shared pool)")
                continue
            lo, hi = block(space, chapter)
            if not lo <= num <= hi:
                if (space, num, chapter) in EXCEPT:
                    continue
                belongs = num // (20 if space == "A" else 10) + 1
                outside.append(
                    f"{space}-{num:03d} is in ch{chapter}'s overlay but "
                    f"ch{belongs}'s block "
                    f"({space}-{lo:03d}..{space}-{hi:03d} is ch{chapter}'s)")
    return collisions, outside, pool


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pool", action="store_true",
                    help="list the shared overflow pool")
    args = ap.parse_args()

    held = overlays()
    collisions, outside, pool = report("A", held)

    for line in collisions:
        print("ERROR  collision: " + line)
    for line in outside:
        print("ERROR  out of block: " + line)
    if args.pool or pool:
        print(f"\nshared overflow pool ({len(pool)} id(s)):")
        for line in pool:
            print("  " + line)

    # U-ids: the shared pool only, as an allocator view. See pool_taken.__doc__.
    taken = pool_taken()
    free = [n for n in range(POOL["U"], 1000)
            if n not in taken and n not in RESERVED]
    print(f"\nshared U-id pool: {len(taken)} of 100 spoken for, {len(RESERVED)} reserved; "
          f"next free {', '.join('U-%d' % n for n in free[:5])}")
    print("  (a mention counts as taken: this answers \"what may I use?\", "
          "not \"whose is it?\" -- see the tool's docstring)")
    # NOT named `held`: that name is already a dict in main() whose .values()
    # the summary line sums, and shadowing it crashed the tool at the last
    # line AFTER printing a correct report -- which is why I did not see it
    # on a sliced check of the output.
    unused_res = sorted(n for n in RESERVED if n not in taken)
    if unused_res:
        print("  reserved and not yet used: "
              + ", ".join("U-%d %s" % (n, RESERVED[n]) for n in unused_res))
    if EXCEPT:
        print("\nrecorded exceptions (see this tool's docstring):")
        for space, num, chapter in sorted(EXCEPT):
            print(f"  {space}-{num:03d}  ch{chapter}")

    total = sum(len(v) for v in held.values())
    print(f"\n{len(held)} overlay(s), {total} A-id(s): "
          f"{len(collisions)} collision(s), {len(outside)} out of block")
    return 1 if (collisions or outside) else 0


if __name__ == "__main__":
    sys.exit(main())
