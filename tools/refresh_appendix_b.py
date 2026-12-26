"""Re-emit a chapter's Appendix B symbol section from its notation file.

merge_staging.py appends the section only when the label is absent, so a
notation file edited after its chapter merged never reaches the reader
(D-1076). This tool replaces an existing section in place.

    python tools/refresh_appendix_b.py            # dry run, every chapter
    python tools/refresh_appendix_b.py 12 --write # apply one

LIMIT: pass ONE chapter per run. Rewriting a section shifts every
later line, and the loop reuses its section index, so a second
chapter in the same run is mis-bounded and the row-loss gate
refuses it. The gate holding is why that is harmless.

It rebuilds ONLY the per-chapter symbol table. The shared conflicts
section is merged row by row by merge_staging and is left alone.
"""
from __future__ import annotations

import io
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import yaml

import merge_staging as ms

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
APPX = os.path.join(ROOT, 'appendices', 'B-symbols-units.qmd')
FA = ms.FA


def body_rows(path):
    'The symbol table rows of a notation file, as merge_staging emits them.'
    note = io.open(path, encoding='utf-8').read()
    sym = None
    for t in ms.tables(note):
        if ms.cells(t[0])[:2] == ['نماد', 'معنا']:
            sym = t
            break
    if sym is None:
        return None
    out = []
    for r in sym[2:]:
        if r.startswith('|'):
            out.append('| ' + ' | '.join(ms.cells(r)[:3]) + ' |')
    return out


def title_of(n):
    o = yaml.safe_load(io.open(os.path.join(ROOT, 'outline', 'chapters.yml'),
                               encoding='utf-8').read())
    for p in o['parts']:
        for c in p['chapters']:
            if int(c['n']) == n:
                return c['title_fa']
    return ''


def section(n, rows):
    nn = '%02d' % n
    fa = str(n).translate(FA)
    head = ('## نمادهای فصل ' + fa + ' — ' + title_of(n)
            + ' {#sec-app-b-ch' + nn + '}')
    cap = ': نمادهای فصل ' + fa + ' {#tbl-app-b-ch' + nn + '}'
    return (head + chr(10) * 2
            + '| نماد | معنا | یکا |' + chr(10) + '|---|---|---|' + chr(10)
            + chr(10).join(rows) + chr(10) * 2 + cap + chr(10) * 2)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    write = '--write' in sys.argv
    s = io.open(APPX, encoding='utf-8', newline='').read()
    nl = chr(13) + chr(10) if chr(13) + chr(10) in s else chr(10)
    lines = s.split(nl)
    heads = [(i, l) for i, l in enumerate(lines)
             if l.startswith('## ') and not l.startswith('###')]
    changed = 0
    todo = [int(a) for a in args] if args else None
    for k, (i, l) in enumerate(heads):
        m = re.search(r'sec-app-b-ch(' + chr(92) + 'd+)', l)
        if not m:
            continue
        n = int(m.group(1))
        if todo is not None and n not in todo:
            continue
        p = os.path.join(ROOT, 'outline', 'staging', 'ch%02d-notation.md' % n)
        if not os.path.exists(p):
            continue
        rows = body_rows(p)
        if not rows:
            continue
        end = heads[k + 1][0] if k + 1 < len(heads) else len(lines)
        cur = nl.join(lines[i:end])
        new = section(n, rows).replace(chr(10), nl)
        have = len([x for x in cur.split(nl)
                    if x.strip().startswith('|')
                    and not re.match(r'^\|[-: |]+\|$',
                                     x.strip())]) - 1
        if cur.rstrip() == new.rstrip():
            print('  ch%-3d %d rows, already current' % (n, len(rows)))
            continue
        # SAFETY (D-941(c)): Appendix B is hand-fixable, and those fixes
        # persist precisely because merge_staging never rewrites a section.
        # So never lose a row a reader can see. Compare on the symbol cell:
        # a hand-corrected meaning or unit still counts as present, while a
        # row that would VANISH blocks the rewrite.
        def _sym(line):
            c = ms.cells(line)
            return c[0] if c else ''
        have_syms = [_sym(x) for x in cur.split(nl)
                     if x.strip().startswith('|')
                     and not re.match(r'^[|: -]+$', x.strip().strip('|'))]
        new_syms = set(_sym(x) for x in rows)
        lost = [x for x in have_syms if x and x not in new_syms
                and x not in ('نماد',)]
        if lost:
            print('  ch%-3d %d rows in source: REFUSED, %d row(s) would be '
                  'LOST: %s' % (n, len(rows), len(lost),
                                ', '.join(lost[:6])))
            continue
        print('  ch%-3d %d rows in source, %d in appendix -> %s'
              % (n, len(rows), have,
                 'REWRITTEN' if write else 'would rewrite'))
        changed += 1
        if write:
            s = s.replace(cur, new, 1)
            lines = s.split(nl)
            heads = [(a, b) for a, b in enumerate(lines)
                     if b.startswith('## ') and not b.startswith('###')]
    if write and changed:
        io.open(APPX, 'w', encoding='utf-8', newline='').write(s)
        print('  wrote %s' % os.path.relpath(APPX, ROOT))
    print('  %d section(s) %s' % (changed, 'rewritten' if write else 'stale'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
