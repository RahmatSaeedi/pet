"""One-off builder of data/nuclear.d/ch32.yml (Chapter 32 source-term data).

NOT part of run_all: it needs the downloaded ENDF/B-VIII.0 files.
  python build_overlay.py <dir with dec-*.endf> <n-008_O_016.endf> <air.html>
Files were read on 2026-12-03 from
  https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_decay.zip
  https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_neutrons.zip
  https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/air.html
(the zips were read member by member with HTTP range requests).
"""
import glob
import os
import re
import sys

import numpy as np
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import endf_read as er  # noqa: E402

ddir, o16, airhtml = sys.argv[1:4]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "nuclear.d", "ch32.yml")

nucs = {}
for fn in sorted(glob.glob(os.path.join(ddir, "dec-*.endf"))):
    m = re.match(r"dec-\d+_([A-Za-z]+)_(\d+)(m\d)?\.endf", os.path.basename(fn))
    el, a, iso = m.group(1), int(m.group(2)), m.group(3)
    name = f"{el}-{a}" + ("m" if iso == "m1" else (iso or "") if iso else "")
    if iso == "m2":
        name = f"{el}-{a}m2"
    T, E, modes, sp = er.decay(fn)
    lines = []
    for styp in (0.0, 9.0):
        for e, de, i in sp.get(styp, {}).get("lines", []):
            if e >= 30e3 and i >= 1e-4:
                lines.append([round(e / 1e3, 4), float(f"{i:.6g}")])
    lines.sort()
    nucs[name] = {"half_life_s": float(f"{T:.8g}"),
                  "mean_photon_keV": float(f"{E[2] / 1e3:.6g}"),
                  "mean_beta_keV": float(f"{E[0] / 1e3:.6g}"),
                  "lines": lines}

Ep, S, qm, qi = er.mf3(o16, 103)
sel = (Ep >= 10.2e6) & (Ep <= 20.0e6)
t = open(airhtml, encoding="latin1").read()
t = re.sub(r"<[^>]+>", " ", t)
rows = re.findall(r"^\s*([0-9]\.[0-9]{5}E[+-][0-9]{2})\s+([0-9.E+-]+)\s+([0-9.E+-]+)\s*$", t, re.M)
rows = [(float(a), float(c)) for a, b, c in rows]
seen, E_, M_ = set(), [], []
for e, mu in rows:
    if e in seen:
        continue
    seen.add(e)
    E_.append(e)
    M_.append(mu)

doc = {
    "photon32": {
        "source": "ENDF/B-VIII.0 decay sublibrary (NNDC, from ENSDF); lines: STYP 0 gamma and STYP 9 X-ray+annihilation, E >= 30 keV and I >= 1e-4 per decay of the parent",
        "retrieved": "2026-12-03",
        "unit": "half_life_s in s; lines [E keV, photons per decay of the listed nuclide]; mean_photon_keV = ENDF mean gamma + X-ray + 511 energy per decay",
        "nuclides": nucs,
    },
    "o16_np": {
        "source": "ENDF/B-VIII.0 n-008_O_016.endf MF3/MT103 (Q = %.4f MeV)" % (qm / 1e6),
        "retrieved": "2026-12-03",
        "E_MeV": [float(f"{x / 1e6:.6g}") for x in Ep[sel]],
        "sigma_b": [float(f"{x:.6g}") for x in S[sel]],
    },
    "air32": {
        "source": "NIST X-ray mass attenuation coefficients, Air, Dry (Near Sea Level), mu_en/rho; composition and density NIST Table 2",
        "retrieved": "2026-12-03",
        "E_MeV": E_,
        "mu_en_rho_cm2_g": M_,
        "density_g_cm3": 1.205e-3,
        "mass_fraction": {"C": 0.000124, "N": 0.755268, "O": 0.231781, "Ar": 0.012827},
    },
    "ar40": {
        "sigma_th_b": {"value": 0.660, "unc": 0.010,
                       "source": "Mughabghab (Atlas of Neutron Resonances) thermal value, as adopted in IAEA-NDS EXFOR entry 14568 / PGAA database; Atlas itself not opened",
                       "tag": "b", "retrieved": "2026-12-03"},
        "abundance_Ar40": {"value": 0.996035, "source": "IUPAC isotopic composition (CIAAW), argon; value to be confirmed against the table",
                           "tag": "b", "retrieved": "2026-12-03"},
    },
}
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("# Chapter 32 source-term data (built by companion/ch32/build_overlay.py, 2026-12-03)\n")
    yaml.safe_dump(doc, fh, sort_keys=False, allow_unicode=True, width=120, default_flow_style=None)
print("wrote", os.path.abspath(OUT), len(nucs), "nuclides;", len(E_), "air points;", int(sel.sum()), "O16 points")
