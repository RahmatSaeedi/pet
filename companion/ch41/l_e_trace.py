"""Lesson sec-ch41-e-trace: the book as its own traceability dataset (A-815), snapshot of
2026-12-03: coverage items (requirements) -> sections (design) -> sections that include
program output (verification); hand-over keys: producers -> readers.
Output: expected/l_e_trace.txt"""
import common as c
from common import Report


def main():
    s = c.snap()
    t, h = s["trace"], s["handover"]
    r = Report()
    c.header(r, "traceability of the book's own requirements, chapters 1-40")
    r.line()
    # [start: solve]
    r.line("item kind   items  mapped  labels ok  with program  sections/item")
    for k, v in t["by_kind"].items():
        r.line(f"{k:<10}{v['items']:7d}{v['mapped']:8d}"
               f"{v['all_labels_resolve']:11d}"
               f"{v['with_program_section']:14d}"
               f"{v['sections_per_item']:14.2f}")
    r.line()
    tot = t["items_total_1_to_40"]
    r.kv("items in chapters 1-40", tot, "d")
    r.kv("items of the whole book (73 chapters)", t["items_total_book"], "d")
    mapped = sum(v["mapped"] for v in t["by_kind"].values())
    r.kv("widow items (requirement, no section) in 1-40", tot - mapped, "d")
    r.kv("lesson-level sections in 1-40", t["lessons"], "d")
    r.kv("orphan lessons (no requirement cites)", t["lessons_uncited"], "d")
    r.kv("orphan share", t["lessons_uncited"] / t["lessons"], ".3f")
    b = t["by_kind"]["bullet"]
    r.kv("bullet items with program evidence",
         b["with_program_section"] / b["items"], ".3f")
    ex = t["by_kind"]["example"]
    r.kv("example items with program evidence",
         ex["with_program_section"] / ex["items"], ".3f")
    r.line()
    r.kv("labels cited across the book", t["cited_labels"], "d")
    r.kv("cited labels not found on disk", t["cited_labels_not_found"], "d")
    # A label that EXISTS but is not a section label (a figure, table, equation
    # or example) is a different fault from a missing one: the link works but
    # the trace does not, because the citation never reaches a lesson.
    r.kv("cited labels that are not a section",
         t["cited_labels_not_section"], "d")
    r.kv("hand-over files (producer chapters)", h["producer_chapters"], "d")
    r.kv("published leaf keys", h["leaf_keys"], "d")
    r.kv("read by another chapter", h["keys_read_by_another_chapter"], "d")
    r.kv("share read by another chapter",
         h["keys_read_by_another_chapter"] / h["leaf_keys"], ".3f")
    r.kv("producer-consumer pairs", len(h["read_pairs"]), "d")
    # [end: solve]
    r.save("companion/ch41/expected/l_e_trace.txt")
    return s


if __name__ == "__main__":
    main()
