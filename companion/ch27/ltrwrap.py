"""Wrap the book-specific Latin names of generated Persian prose in LTR spans."""
from __future__ import annotations

import re

TOKENS = ["RA-3/RA-10", "SAFARI-1", "LVR-15", "KARPOV", "NECSA", "MURR", "MARIA",
          "OPAL", "RIAR", "HFR", "BR-2", "BR2", "RA-3", "EOB", "EOP", "NEA", "IAEA",
          "HEU", "LEU", "ORC", "SQ"]

_PROT = re.compile(r"(\$[^$]*\$|`[^`]*`|\[[^\]]*\]\{\.ltr\}|@[A-Za-z0-9:_-]+"
                   r"|\{#[^}]*\})")
_PAT = re.compile(r"(?<![A-Za-z0-9\-/])(" + "|".join(re.escape(t) for t in TOKENS)
                  + r")(?![A-Za-z0-9\-])")


def wrap_file(path: str) -> None:
    text = open(path, encoding="utf-8", newline="").read()
    out = []
    for line in text.split("\n"):
        parts = _PROT.split(line)
        out.append("".join(p if k % 2 else _PAT.sub(r"[\1]{.ltr}", p)
                           for k, p in enumerate(parts)))
    open(path, "w", encoding="utf-8", newline="").write("\n".join(out))
