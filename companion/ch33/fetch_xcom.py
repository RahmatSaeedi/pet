"""Fetch NIST XCOM partial photon cross sections for the elements this chapter
needs and write them (with source and retrieval date) to data/nuclear.d/ch33.yml.

This is a ONE-OFF data-acquisition script, not part of run_all: the output is
the kept data file.  Run:  python fetch_xcom.py  (needs network).
Source: NIST XCOM (Berger, Hubbell, Seltzer, Chang, Coursey, Sukumar, Zucker,
Olsen), https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html
"""
import datetime
import html
import re
import sys
import urllib.parse
import urllib.request

import yaml

ELEMENTS = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "Na": 11, "Mg": 12, "Al": 13,
            "Si": 14, "P": 15, "S": 16, "Ar": 18, "K": 19, "Ca": 20, "Ti": 22,
            "Fe": 26, "As": 33, "Pb": 82}
EXTRA_E = [0.511, 0.662, 1.173, 1.25, 1.332, 2.223, 4.0, 6.13, 7.0, 8.0, 10.0,
           12.0, 15.0, 20.0]
URL = "https://physics.nist.gov/cgi-bin/Xcom/xcom3_1"
NUM = r"[-+]?\d\.\d+E[-+]\d+"


def fetch(z: int) -> list[list[float]]:
    data = {"ZNum": str(z), "OutOpt": "PIC", "Graph0": "on", "NumAdd": "1",
            "Energies": "\n".join(str(e) for e in EXTRA_E), "Output": "on",
            "WindowXmin": "0.001", "WindowXmax": "100000"}
    req = urllib.request.Request(URL, urllib.parse.urlencode(data).encode(),
                                 headers={"User-Agent": "Mozilla/5.0"})
    page = urllib.request.urlopen(req, timeout=60).read().decode("latin1")
    text = html.unescape(re.sub(r"<[^>]*>", " ", page))
    rows = []
    for line in text.split("\n"):
        nums = re.findall(NUM, line)
        if len(nums) == 8 and "E" in line:
            rows.append([float(x) for x in nums])
    return rows


# ---------------------------------------------------------------------------
# NIST compound tables (Hubbell and Seltzer, NISTIR 5632): mu/rho and mu_en/rho
# on NIST's own energy grid, plus the composition and density of Table 2.
COMPOUNDS = {"concrete": ("concrete", "Concrete, Ordinary"),
             "water": ("water", "Water, Liquid"),
             "air": ("air", "Air, Dry (near sea level)"),
             "lead_glass": ("lead-glass", "Glass, Lead")}
BASE = "https://physics.nist.gov/PhysRefData/XrayMassCoef/"


def _text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    page = urllib.request.urlopen(req, timeout=60).read().decode("latin1")
    return html.unescape(re.sub(r"<[^>]*>", " ", page))


def composition(tab2: str, name: str) -> dict:
    i = tab2.index(name)
    lines = [l.strip() for l in tab2[i:].split("\n") if l.strip()]
    z_over_a, i_ev, rho = lines[1], lines[2], lines[3]
    comp = {}
    for l in lines[4:]:
        m = re.match(r"(\d+):\s*([0-9.]+)$", l)
        if not m:
            break
        comp[int(m.group(1))] = float(m.group(2))
    return {"z_over_a": float(z_over_a), "I_eV": float(i_ev),
            "density_g_cm3": float(rho), "mass_fraction_by_Z": comp}


def compound_rows(page: str) -> list[list[float]]:
    rows, seen = [], None
    for l in page.split("\n"):
        nums = re.findall(NUM, l)
        if len(nums) == 3:
            rows.append([float(x) for x in nums])
    return rows


def main() -> None:
    today = datetime.date.today().isoformat()
    out = {}
    for sym, z in ELEMENTS.items():
        rows = fetch(z)
        keep = [r for r in rows if 0.01 <= r[0] <= 20.0]
        if not keep:
            sys.exit(f"no rows for {sym}")
        out[sym] = {"Z": z,
                    "columns": ["E_MeV", "coherent", "incoherent", "photoelectric",
                                "pair_nuclear", "pair_electron", "total_with_coh",
                                "total_without_coh"],
                    "unit": "cm2/g", "rows": keep}
        print(sym, z, len(keep), "rows")
    tab2 = _text(BASE + "tab2.html")
    comps = {}
    for key, (page, name) in COMPOUNDS.items():
        entry = composition(tab2, name)
        try:
            rows = compound_rows(_text(BASE + f"ComTab/{page}.html"))
        except Exception:
            rows = []
        if rows:
            entry["columns"] = ["E_MeV", "mu_rho", "mu_en_rho"]
            entry["rows"] = [r for r in rows if 0.01 <= r[0] <= 20.0]
        comps[key] = entry
        print(key, entry["density_g_cm3"], len(entry.get("rows", [])))
    doc = {"shielding_xs": {
        "source": "NIST XCOM photon cross sections database (Berger et al.), "
                  "physics.nist.gov/PhysRefData/Xcom, element tables, cm2/g",
        "retrieved": today, "tag": "a", "elements": out,
        "compounds_nist": comps}}
    path = "../../data/nuclear.d/ch33.yml"
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# Chapter 33 nuclear-data overlay: NIST XCOM partial photon cross sections\n"
                 "# (coherent, incoherent, photoelectric, pair) per element, cm2/g, 0.01-20 MeV.\n"
                 "# Fetched by companion/ch33/fetch_xcom.py (tag a: evaluated data, NIST XCOM).\n")
        yaml.safe_dump(doc, fh, sort_keys=False, default_flow_style=None, width=100)
    print("wrote", path)


if __name__ == "__main__":
    main()
