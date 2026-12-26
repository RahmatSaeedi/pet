#!/usr/bin/env python3
"""Import the binding brief into the outline, the coverage matrix and the
worked-example register (run once at set-up; re-run only with --force).

    python tools/import_brief.py            # writes the three files if absent
    python tools/import_brief.py --force    # overwrite (keeps nothing!)

Reads  ../claude-pet-isotope-reactor-engineering-book-brief-v3.md
Writes outline/chapters.yml, outline/coverage.yml, outline/worked-examples.yml

Every bullet of the brief becomes a coverage item, so no plan item can be lost
by hand-copying: theory bullets (kind bullet, id chNN-tK), key derivations
(bullet, chNN-dK), worked examples (example, chNN-weM), deliverables, design
studios, boundaries and companion notes (pattern/audit), plus the twelve
headings of the chapter template (pattern, chNN-pK).
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BRIEF = os.path.normpath(os.path.join(
    ROOT, "..", "claude-pet-isotope-reactor-engineering-book-brief-v3.md"))
PLAN_REL = "../claude-pet-isotope-reactor-engineering-book-brief-v3.md"

SLUGS = {
    1: "clinical-need-to-requirements", 2: "pet-imaging-physics",
    3: "nuclear-physics-of-production", 4: "decay-chains-and-generators",
    5: "production-route-selection", 6: "neutron-interactions-and-spectra",
    7: "transport-and-diffusion", 8: "slowing-down-and-multigroup",
    9: "multiplication-lattice-homogenization", 10: "two-group-reflectors-flux-traps",
    11: "perturbation-adjoint-worth", 12: "point-kinetics",
    13: "dynamics-feedback-stability", 14: "burnup-poisons-core-management",
    15: "reactivity-control-core-design", 16: "computational-methods-nuclear-data",
    17: "sensitivity-and-uncertainty", 18: "neutron-detection-flux-measurement",
    19: "plate-fuel-heat-conduction", 20: "plate-assembly-hydraulics",
    21: "convection-hot-channel", 22: "decay-heat-natural-circulation",
    23: "gamma-heating-targets", 24: "research-reactor-materials",
    25: "activation-equation", 26: "irradiation-positions-targets",
    27: "fission-product-isotopes", 28: "cyclotron-physics",
    29: "cyclotron-targetry", 30: "radionuclide-measurement-qc",
    31: "multipurpose-reactor-use", 32: "campus-radiation-sources",
    33: "shielding-theory", 34: "shielding-pet-hotlab-cyclotron",
    35: "dosimetry-alara-monitoring", 36: "safety-principles-graded-approach",
    37: "deterministic-safety-analysis", 38: "psa-and-reliability",
    39: "source-term-dispersion", 40: "licensing-and-sar",
    41: "design-process-design-basis", 42: "site-evaluation-external-hazards",
    43: "campus-master-plan-zoning", 44: "architecture-human-factors",
    45: "structural-seismic-methods", 46: "pool-structures-concrete",
    47: "civil-foundations-drainage", 48: "pool-primary-cooling",
    49: "secondary-cooling-heat-rejection", 50: "water-chemistry-purification",
    51: "ventilation-confinement-gmp-air", 52: "electrical-power",
    53: "ic-data-cyber-governance", 54: "fire-protection",
    55: "radioactive-waste-systems", 56: "auxiliary-systems",
    57: "hot-cells", 58: "radiopharmacy-gmp-qc", 59: "cyclotron-facility-design",
    60: "pet-ct-suite-design", 61: "logistics-packaging-transport",
    62: "procurement-contracts-vendors", 63: "design-assurance-configuration",
    64: "construction-management-quality", 65: "verification-commissioning-readiness",
    66: "operations-maintenance-ram-ageing", 67: "physical-protection-emergency-governance",
    68: "decommissioning", 69: "cost-schedule-risk-economics",
    70: "teaching-cdr", 71: "option-comparison", 72: "coordination-failures-lessons",
    73: "patient-access-evidence",
}

APPENDICES = [
    ("A", "glossary", "واژه‌نامه فارسی–انگلیسی", "Glossary and acronyms"),
    ("B", "symbols-units", "نمادها و یکاها", "Symbols and SI units"),
    ("C", "nuclear-data-sheet", "برگه داده‌های هسته‌ای", "Nuclear data sheet"),
    ("D", "homayoun-data-register", "ثبت داده‌های پردیس همایون", "Homayoun data register"),
    ("E", "worked-example-register", "فهرست مثال‌های حل‌شده", "Worked-example register"),
    ("F", "companion-scripts", "اسکریپت‌های پایتون همراه", "Companion Python scripts"),
    ("G", "answers", "پاسخ تمرین‌ها", "Answers to exercises"),
    ("H", "benchmarks-validation", "بنچمارک‌ها و منابع صحه‌گذاری", "Benchmarks and validation sources"),
    ("I", "management-templates", "الگوهای مدیریتی", "Management templates"),
    ("J", "facility-design-templates", "الگوهای طراحی تأسیسات", "Facility-design templates"),
    ("K", "design-review-checklists", "فهرست بررسی طراحی به تفکیک رشته", "Design-review checklists"),
    ("L", "cdr-structure", "ساختار گزارش طراحی مفهومی", "Teaching CDR outline and DS map"),
    ("M", "verified-bibliography", "کتاب‌نامه تأییدشده", "Verified bibliography"),
]

# The twelve headings of the chapter template (brief §5.1)
PATTERN = [
    "هدف فصل و پرسش‌های مهندسی", "پیش‌نیازها", "پیامدهای یادگیری", "نظریه",
    "اشتقاق‌های کلیدی", "مثال‌های حل‌شده", "پیامدها برای پردیس همایون",
    "ابزارهای محاسباتی و صحه‌گذاری", "خطاهای رایج", "تمرین‌ها", "منابع",
    "کادر «خارج از دامنه این کتاب»",
]

# Provisional print volumes (author decision pending, see CLAUDE.md U-001):
# whole parts, roughly 350-900 pages each at the 70-page chapter minimum.
VOLUMES = [
    {"n": 1, "chapters": "1-5", "parts": ["I"], "status": "provisional"},
    {"n": 2, "chapters": "6-18", "parts": ["II"], "status": "provisional"},
    {"n": 3, "chapters": "19-31", "parts": ["III", "IV"], "status": "provisional"},
    {"n": 4, "chapters": "32-40", "parts": ["V", "VI"], "status": "provisional"},
    {"n": 5, "chapters": "41-47", "parts": ["VII", "VIII"], "status": "provisional"},
    {"n": 6, "chapters": "48-56", "parts": ["IX"], "status": "provisional"},
    {"n": 7, "chapters": "57-69", "parts": ["X", "XI"], "status": "provisional"},
    {"n": 8, "chapters": "70-73 and appendices A-M", "parts": ["XII"], "status": "provisional"},
]


def clean(text: str) -> str:
    text = re.sub(r"\*\*", "", text).strip()
    return text.rstrip(";.").strip()


def parse(brief: str):
    lines = brief.splitlines()
    parts, chapters = [], {}
    cur_part = cur_ch = None
    section = None            # theory | derivations | examples | ds | other
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.match(r"^## Part ([IVX]+) — (.+)$", line)
        if m:
            fa = clean(lines[i + 1])
            cur_part = {"roman": m.group(1), "title_en": m.group(2).strip(),
                        "title_fa": fa, "chapters": []}
            parts.append(cur_part)
            i += 2
            continue
        m = re.match(r"^### (\d+)\. (.+)$", line)
        if m:
            n = int(m.group(1))
            fa = clean(lines[i + 1])
            cur_ch = {"n": n, "title_en": m.group(2).strip(), "title_fa": fa,
                      "theory": [], "derivations": [], "examples": [], "other": []}
            chapters[n] = cur_ch
            cur_part["chapters"].append(n)
            section = None
            i += 2
            continue
        if line.startswith("## ") or line.startswith("# "):
            cur_ch = None if not line.startswith("## Part") else cur_ch
        if cur_ch is not None:
            s = line.strip()
            if s.startswith("- **Theory:**"):
                section = "theory"
            elif s.startswith("- **Key derivations:**"):
                rest = s.split("**Key derivations:**", 1)[1].strip()
                section = "derivations"
                if rest:
                    cur_ch["derivations"].append(clean(rest))
            elif s.startswith("- **Worked examples:**"):
                section = "examples"
            elif s.startswith("- **Metrics:**"):
                section = "theory"
            elif s.startswith("- **Design studio"):
                section = "ds"
                cur_ch["other"].append(("pattern", clean(s[2:])))
            elif s.startswith("- **") and line.startswith("- "):
                section = "other"
                cur_ch["other"].append(("pattern" if "Deliverable" in s else "audit",
                                        clean(s[2:])))
            elif line.startswith("  - ") or line.startswith("   - "):
                item = clean(s[2:])
                if section == "theory":
                    cur_ch["theory"].append(item)
                elif section == "derivations":
                    cur_ch["derivations"].append(item)
                elif section == "examples":
                    cur_ch["examples"].append(item)
                elif section == "ds":
                    cur_ch["other"].append(("pattern", "DS: " + item))
                else:
                    cur_ch["other"].append(("bullet", item))
            elif line.startswith("- ") and section is None and cur_ch["n"] >= 70:
                cur_ch["theory"].append(clean(s[2:]))
            elif line and not line.startswith(" ") and not line.startswith("-") \
                    and cur_ch["n"] >= 70 and not line.startswith("**") \
                    and not line.startswith("#") and not line.startswith("---"):
                cur_ch["other"].append(("bullet", clean(line)))
        i += 1
    return parts, chapters


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    with open(BRIEF, encoding="utf-8") as fh:
        parts, chapters = parse(fh.read())
    assert len(chapters) == 73, len(chapters)
    assert len(parts) == 12, len(parts)
    assert sorted(chapters) == list(range(1, 74))

    out_paths = [os.path.join(ROOT, "outline", f) for f in
                 ("chapters.yml", "coverage.yml", "worked-examples.yml")]
    if not args.force:
        for p in out_paths:
            if os.path.exists(p) and "sample-chapter" not in open(p, encoding="utf-8").read() \
                    and "ch01-b1" not in open(p, encoding="utf-8").read():
                sys.exit(f"import_brief: {p} exists; use --force to overwrite")

    # ---------------- outline/chapters.yml ----------------
    fa_ord = ["اول", "دوم", "سوم", "چهارم", "پنجم", "ششم", "هفتم", "هشتم", "نهم",
              "دهم", "یازدهم", "دوازدهم"]
    outline = {"volumes": VOLUMES, "parts": [], "appendices": []}
    for p in parts:
        chs = []
        for n in p["chapters"]:
            c = chapters[n]
            entry = {"n": n, "slug": SLUGS[n], "title_fa": c["title_fa"],
                     "title_en": c["title_en"], "pages": 70, "status": "planned"}
            if c["theory"]:
                entry["objectives"] = c["theory"][:12]
            chs.append(entry)
        outline["parts"].append({"title_fa": p["title_fa"], "title_en": p["title_en"],
                                 "roman": p["roman"], "chapters": chs})
    for ident, slug, fa, en in APPENDICES:
        outline["appendices"].append({"id": ident, "slug": slug, "title_fa": fa,
                                      "title_en": en, "status": "planned"})
    header = open(os.path.join(ROOT, "outline", "_chapters_header.txt"),
                  encoding="utf-8").read() if os.path.exists(
        os.path.join(ROOT, "outline", "_chapters_header.txt")) else ""
    with open(out_paths[0], "w", encoding="utf-8", newline="\n") as fh:
        fh.write(header)
        yaml.safe_dump(outline, fh, allow_unicode=True, sort_keys=False, width=100)

    # ---------------- outline/coverage.yml ----------------
    cov = {"plan": PLAN_REL, "chapters": {}}
    for n in range(1, 74):
        c = chapters[n]
        items = []
        for k, t in enumerate(c["theory"], 1):
            items.append({"id": f"ch{n:02d}-t{k}", "kind": "bullet", "text": t, "sections": []})
        for k, t in enumerate(c["derivations"], 1):
            items.append({"id": f"ch{n:02d}-d{k}", "kind": "bullet",
                          "text": "derivation: " + t, "sections": []})
        for k, t in enumerate(c["examples"], 1):
            items.append({"id": f"ch{n:02d}-we{k}", "kind": "example", "text": t, "sections": []})
        for k, (kind, t) in enumerate(c["other"], 1):
            items.append({"id": f"ch{n:02d}-x{k}", "kind": kind, "text": t, "sections": []})
        for k, t in enumerate(PATTERN, 1):
            items.append({"id": f"ch{n:02d}-p{k}", "kind": "pattern", "text": t, "sections": []})
        cov["chapters"][n] = items
    with open(out_paths[1], "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# COVERAGE MATRIX - generated from the brief by tools/import_brief.py,\n"
                 "# then maintained by hand: fill `sections` as each chapter is written.\n"
                 "# Checked by: python tools/check_coverage.py\n")
        yaml.safe_dump(cov, fh, allow_unicode=True, sort_keys=False, width=110)

    # ---------------- outline/worked-examples.yml ----------------
    reg = []
    for n in range(1, 74):
        for t in chapters[n]["examples"]:
            m = re.match(r"WE (\d+)-(\d+) \(([A-Z/]+)\):\s*(.+)$", t)
            if not m:
                continue
            reg.append({"id": f"WE {m.group(1)}-{m.group(2)}", "chapter": n,
                        "tags": m.group(3), "title_en": m.group(4).strip(),
                        "label": f"exm-ch{n:02d}-we{int(m.group(2))}",
                        "script": "", "data": "", "status": "planned"})
    with open(out_paths[2], "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# WORKED-EXAMPLE REGISTER (Appendix E source). Generated from the brief;\n"
                 "# fill script/data/status as examples are written. Extra examples\n"
                 "# beyond the brief's minimum get ids like 'WE 1-7' with tags too.\n")
        yaml.safe_dump({"examples": reg}, fh, allow_unicode=True, sort_keys=False, width=110)

    n_items = sum(len(v) for v in cov["chapters"].values())
    print(f"import_brief: {len(parts)} parts, {len(chapters)} chapters, "
          f"{len(APPENDICES)} appendices, {n_items} coverage items, {len(reg)} worked examples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
