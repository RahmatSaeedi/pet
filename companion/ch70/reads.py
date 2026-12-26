r"""LONG program (about an hour on a loaded machine): which Part of the book does each design studio read?

  python -X utf8 companion/ch70/reads.py COPY_OF_THE_PROJECT
Runs every ds*.py of the eleven studio chapters in a COPY of the project with an audit hook that notes each file opened under
companion/chNN, and writes expected/reads.json: studio -> list of chapters whose outputs or programs it opened.  An opened
helper program counts as a read, so the count is an upper estimate; numbers typed again in a register file are NOT seen here."""
import glob
import json
import os
import subprocess
import sys

import common as c

PARTS = [(1, 5), (6, 18), (19, 24), (25, 31), (32, 35), (36, 40), (41, 44), (45, 47), (48, 56), (57, 61), (62, 69)]
HOOK = r"""
import re, runpy, sys, os
pat, seen = re.compile(r'companion[\\/]ch(\d\d)[\\/]'), set()
def hook(ev, a):
    if ev == 'open' and isinstance(a[0], str):
        k = pat.search(a[0])
        if k: seen.add(k.group(1))
sys.addaudithook(hook)
p = sys.argv[1]; sys.argv = [p]; sys.path.insert(0, os.path.dirname(p))
try: runpy.run_path(p, run_name='__main__')
finally: sys.stderr.write('\nREADS ' + ' '.join(sorted(seen)))
"""


def part(ch):
    return next((i + 1 for i, (a, b) in enumerate(PARTS) if a <= ch <= b), None)


def pairs(reads):
    """Ordered pairs (from, to) of report sections joined by at least one read."""
    return sorted({(part(int(ch)), int(s)) for s, v in reads.items() for ch in v if part(int(ch)) not in (None, int(s))})


if __name__ == "__main__":
    box, out = os.path.abspath(sys.argv[1]), {}
    for s, ch in c.STUDIO_CH.items():
        seen = set()
        for p in sorted(glob.glob(os.path.join(box, "companion", f"ch{ch:02d}", "ds*.py"))):
            if p.endswith(("_lib.py", "_streets.py", "_causes.py", "_fig.py")):
                continue
            env = dict(os.environ, PYTHONUTF8="1", PYTHONPATH=os.path.join(box, "companion"))
            r = subprocess.run([sys.executable, "-c", HOOK, p], cwd=box, env=env, capture_output=True, encoding="utf-8", errors="replace")
            if r.returncode:
                raise SystemExit(f"{p}: exit {r.returncode}" + c.NL + r.stderr[-400:])
            seen |= {int(x) for x in r.stderr.rsplit("READS", 1)[1].split()}
        out[s] = sorted(seen)
        print(s, out[s], flush=True)
    with open(os.path.join(c.HERE, "expected", "reads.json"), "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(out, fh, indent=1)
        fh.write(c.NL)
    print(len(pairs(out)), "of 55 pairs are joined by a read")
