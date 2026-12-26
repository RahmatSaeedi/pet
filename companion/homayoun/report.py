"""Program output for the book: every printed line is at most 78 columns.

A chapter program builds a Report, adds lines and tables, and saves it to
companion/chNN/expected/<name>.txt; the book includes that file verbatim
(theme/include-code.lua). Tests never call Report.save.
"""
from __future__ import annotations

import os

WIDTH = 78
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def fmt(x, spec: str) -> str:
    """Format one cell; strings pass through."""
    if isinstance(x, str):
        return x
    return format(x, spec)


class Report:
    def __init__(self) -> None:
        self.lines: list[str] = []

    def line(self, text: str = "") -> "Report":
        for part in str(text).split("\n"):
            if len(part) > WIDTH:
                raise ValueError(f"output line over {WIDTH} columns: {part!r}")
            self.lines.append(part.rstrip())
        return self

    def kv(self, key: str, value, spec: str = "", unit: str = "",
           width: int = 34) -> "Report":
        """'key ........ value unit' with the value right after a dotted leader."""
        val = fmt(value, spec) if spec else str(value)
        lead = key + " " + "." * max(2, width - len(key) - 1)
        return self.line(f"{lead} {val} {unit}".rstrip())

    def table(self, headers: list[str], rows: list[list], specs: list[str],
              widths: list[int] | None = None) -> "Report":
        cells = [[fmt(v, s) for v, s in zip(r, specs)] for r in rows]
        if widths is None:
            widths = [max(len(h), *(len(c[i]) for c in cells)) if cells else len(h)
                      for i, h in enumerate(headers)]
        def row(vals):
            out = []
            for i, (v, w) in enumerate(zip(vals, widths)):
                out.append(v.ljust(w) if i == 0 else v.rjust(w))
            return "  ".join(out)
        self.line(row(headers))
        self.line("  ".join("-" * w for w in widths))
        for c in cells:
            self.line(row(c))
        return self

    def text(self) -> str:
        return "\n".join(self.lines) + "\n"

    def save(self, rel_path: str) -> str:
        """Write to a path relative to the project root; print it; return it."""
        path = os.path.join(ROOT, rel_path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(self.text())
        print(self.text(), end="")
        return path


def write_csv(rel_path: str, header: list[str], rows: list[list],
              spec: str = ".6g") -> str:
    """Plot data for a figure (diagrams/data/*.csv): numbers only, no text."""
    path = os.path.join(ROOT, rel_path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(",".join(header) + "\n")
        for r in rows:
            fh.write(",".join(format(v, spec) if not isinstance(v, str) else v
                              for v in r) + "\n")
    return path
