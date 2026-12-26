"""Chapter 43 shared helpers: report class, model, constants."""
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402,F401
from homayoun import report as _report  # noqa: E402
from homayoun.report import ROOT  # noqa: E402,F401
import model as m  # noqa: E402,F401

RETRIEVED = "2026-12-03"
OUT = "companion/ch43/expected/"


class Report(_report.Report):
    """The book's report, with long text wrapped instead of refused."""

    def line(self, text=""):
        for part in str(text).split("\n"):
            for x in (textwrap.wrap(part, _report.WIDTH, subsequent_indent="    ") if len(part) > _report.WIDTH else [part]):
                super().line(x)
        return self
