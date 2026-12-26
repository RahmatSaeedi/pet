"""The book's honesty ledger read as data (lessons i-ledger, i-close; WE 40-3).

A-ids: every register entry (data/register.d/*.yml) carries a tag b (a document
or benchmark was read) or c (teaching assumption) and, for c, an A-id.
U-ids: declared in the chapters' u-files, the register overlays and the project
ledger; a U-id's CHAPTER is its block (id // 10 + 1) and ids from 900 up are the
overflow pool. Their CLOSURE ROUTE is guessed by a keyword classifier: a crude
instrument (U-397), whose agreement with a hand reading is printed by WE 40-3."""
import collections
import common as c

PARTS = {"I": range(1, 6), "II": range(6, 19), "III": range(19, 25),
         "IV": range(25, 32), "V": range(32, 36), "VI": range(36, 41)}


def part_of(ch):
    for k, rg in PARTS.items():
        if ch in rg:
            return k
    return "later"


def a_stats():
    ents = c.register_entries()
    by = collections.defaultdict(collections.Counter)
    for e in ents:
        by[part_of(e["chapter"])][e["tag"]] += 1
    return ents, by


def u_chapter(uid):
    return "overflow" if uid >= 900 else part_of(uid // 10 + 1)


def u_stats():
    tab = c.u_table()
    by = collections.defaultdict(collections.Counter)
    for uid, (cls, _) in tab.items():
        by[u_chapter(uid)][cls] += 1
    return tab, by
