"""Report built print volumes that are OLDER than the sources they contain.

    python tools/check_volume_freshness.py          # every volume
    python tools/check_volume_freshness.py 6 7      # only these

Nothing else in the project notices that a volume in `_volumes/` no longer
matches the book. A chapter repaired after its volume was built leaves a PDF
and an EPUB that still print the defect, and that is invisible: the file is
there, it opens, every gate passes, and only the mtimes disagree. Before this
tool the question was answered from memory, which is the wrong instrument even
when the answer happens to come out right (D-998).

What counts as a source for volume N:

  * `chapters/NN/*.qmd` and `chapters/NN-*.qmd` for each chapter it holds,
    which covers generated fragments too since those are written into the
    chapter folder;
  * `diagrams/chNN-*` for those chapters, because a rebuilt figure changes
    the page;
  * the SHARED files every volume renders through -- `_quarto.yml`,
    `outline/chapters.yml` and `theme/*` -- reported separately, since one
    touch there makes every volume stale at once and would otherwise drown
    the per-chapter signal;
  * `appendices/**` only for the volume that carries the appendices, not for
    all of them.

Exit status is 0 even when volumes are stale: mid-session staleness is normal
and expected while chapters are being written. The tool reports, it does not
judge.
"""
import glob
import io
import os
import re
import sys
import time

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

SHARED_GLOBS = ("_quarto.yml", "outline/chapters.yml", "theme/*.lua",
                "theme/*.tex", "theme/*.yml", "theme/*.css")
APPENDIX_GLOBS = ("appendices/*.qmd", "appendices/**/*.qmd")


def newest(paths):
    """(mtime, path) of the most recently changed existing file, or (0, None)."""
    best, who = 0.0, None
    for p in paths:
        try:
            t = os.path.getmtime(p)
        except OSError:
            continue
        if t > best:
            best, who = t, p
    return best, who


def expand(globs):
    for g in globs:
        for p in glob.glob(os.path.join(ROOT, g), recursive=True):
            yield p


def chapter_range(value):
    """Chapters named by a volume's `chapters:` field, and whether it carries
    the appendices. The appendix volume spells its range in prose, e.g.
    '70-73 and appendices A-M', so take the FIRST number pair only."""
    text = str(value)
    has_app = "appendic" in text.lower() or "پیوست" in text
    m = re.search(r"(\d+)\s*-\s*(\d+)", text)
    if m:
        return list(range(int(m.group(1)), int(m.group(2)) + 1)), has_app
    m = re.search(r"(\d+)", text)
    if m:
        return [int(m.group(1))], has_app
    return [], has_app


def sources_of(chapters):
    out = []
    for c in chapters:
        out += glob.glob(os.path.join(ROOT, "chapters", "%02d" % c, "*.qmd"))
        out += glob.glob(os.path.join(ROOT, "chapters", "%02d-*.qmd" % c))
        # A volume's diagram SOURCES are the `.tex` and the data they read.
        #
        # This was `diagrams/ch%d-*`, which globbed everything in the
        # directory -- 466 `.tex`, 466 `.svg`, 466 `.pdf`, 200 `.log` and
        # 198 `.aux`. The `.log` and `.aux` are LaTeX build artefacts and
        # can never make a volume stale; the `.svg` and `.pdf` are
        # REGENERATED from the `.tex` by `build_diagrams.py`, so one run of
        # that script moved the mtime of every diagram in the book and
        # reported SEVEN volumes stale at once (3, 4, 5, 6, 7 and 8) when
        # not one of their inputs had changed -- every `.tex` and data file
        # predated its own volume build by days. Acting on that would have
        # cost six full volume rebuilds for byte-identical content
        # (D-1008).
        #
        # Measured before shipping, because a false negative in a gate is
        # worse than a false positive (D-956): the `.tex` set is a COMPLETE
        # index of the diagrams, 466 against 466 `.svg` and 466 `.pdf` with
        # no orphan on either side, so nothing is lost by indexing on it.
        # The `.svg`-to-`.pdf` relationship is not dropped, it is simply
        # owned by the tool built for it: `check_figures.py` compares every
        # pair and exits 1 on a stale one (D-940).
        out += glob.glob(os.path.join(ROOT, "diagrams", "ch%d-*.tex" % c))
        out += glob.glob(os.path.join(ROOT, "diagrams", "data",
                                      "ch%d-*" % c))
    return out


def hhmm(t):
    return time.strftime("%m-%d %H:%M", time.localtime(t)) if t else "-"


def main() -> int:
    want = {int(a) for a in sys.argv[1:] if a.isdigit()}

    path = os.path.join(ROOT, "outline", "chapters.yml")
    out = yaml.safe_load(io.open(path, encoding="utf-8"))
    vols = out.get("volumes") or []
    if not vols:
        print("check_volume_freshness: no `volumes:` in outline/chapters.yml")
        return 0

    sh_t, sh_who = newest(expand(SHARED_GLOBS))
    app_t, app_who = newest(expand(APPENDIX_GLOBS))

    print("shared files newest: %s  (%s)"
          % (hhmm(sh_t), os.path.relpath(sh_who, ROOT) if sh_who else "-"))
    print("appendices   newest: %s  (%s)"
          % (hhmm(app_t), os.path.relpath(app_who, ROOT) if app_who else "-"))
    print()
    print("vol  chapters  built          newest source  state  because")
    print("-" * 78)

    stale, by_shared, unbuilt = [], [], []
    for v in vols:
        n = v.get("n")
        if n is None or (want and n not in want):
            continue
        chapters, has_app = chapter_range(v.get("chapters", ""))
        if not chapters:
            continue

        built, _ = newest(glob.glob(os.path.join(ROOT, "_volumes",
                                                 "*-vol%d.pdf" % n))
                          + glob.glob(os.path.join(ROOT, "_volumes",
                                                   "*-vol%d.epub" % n)))
        label = "%d-%d" % (chapters[0], chapters[-1]) if len(chapters) > 1 \
            else str(chapters[0])
        if has_app:
            label += "+app"

        if not built:
            unbuilt.append(n)
            print("%3d  %-8s  %-13s  %-13s  %-5s" % (n, label, "NOT BUILT",
                                                     "", "-"))
            continue

        own = sources_of(chapters)
        if has_app:
            own += list(expand(APPENDIX_GLOBS))
        src_t, src_who = newest(own)

        if src_t > built:
            stale.append(n)
            state, why = "STALE", os.path.relpath(src_who, ROOT)
        elif sh_t > built:
            by_shared.append(n)
            state, why = "shared", os.path.relpath(sh_who, ROOT) \
                if sh_who else ""
        else:
            state, why = "ok", ""
        print("%3d  %-8s  %-13s  %-13s  %-5s  %s"
              % (n, label, hhmm(built), hhmm(src_t), state, why))

    print()
    print("check_volume_freshness: %d stale on their own chapters%s"
          % (len(stale), (" (" + ", ".join(map(str, stale)) + ")")
             if stale else ""))
    if by_shared:
        print("  %d older than a shared file only: %s"
              % (len(by_shared), ", ".join(map(str, by_shared))))
    if unbuilt:
        print("  %d not built yet: %s"
              % (len(unbuilt), ", ".join(map(str, unbuilt))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
