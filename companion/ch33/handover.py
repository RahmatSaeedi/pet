"""Chapter 33 hand-over (D-929 schema): every key carries
{value, unit, note, tag, source, retrieved}, note/source/retrieved non-empty.

All keys are the book's own arithmetic, tag m (D-936); each note names the tag
of every input it consumed.  KEY NAMES identify an object or a basis (medium,
photon energy, depth in mean free paths, response), never a computed result.

  buildup.<medium>.<E>MeV.at_<x>mfp     air-kerma buildup factor B of an
        isotropic point source in an infinite medium (Monte Carlo, response =
        E (mu_en/rho)_air, no coherent scattering), depth x in mean free paths
        of the SOURCE energy; read by Chapter 23 and Chapter 34
  gp.<medium>.<E>MeV.<par>              G-P parameters b, c, a, Xk, d fitted to
        those points over 0.5-10 mfp (form of Harima et al. 1986)
  kernel.water.1p25MeV.bratio.r_<R>cm
        K with buildup / K without it, for the Chapter 23 kernel (D-935(b))
  attenuation.<medium>.<E>MeV.mu_per_cm_no_coherent  narrow-beam coefficient, no
        coherent scattering (a total coefficient WITH it is 7.8 % higher for lead
        at 0.511 MeV: the name carries the convention, D-943)
  albedo.concrete.0p511MeV.*  dose albedo of a concrete wall (Monte Carlo)
  removal.*, skyshine.*                 see the lessons
Use:  import handover; handover.load()["buildup.concrete.1MeV.at_4mfp"]
Writes expected/handover.json and expected/handover.txt.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

import common as C
from common import m
from homayoun.report import ROOT
import l_buildup as lb
import l_kernel as lk
import l_gpdegeneracy as gd
import l_neutron as ln

JSON = os.path.join(ROOT, "companion", "ch33", "expected", "handover.json")
RETRIEVED = "2026-12-03"
SRC = "Chapter 33 model"
XS_NOTE = ("photon cross sections: NIST XCOM element tables (tag a, retrieved 2026-12-03), "
           "mixture rule; physics list: Klein-Nishina free-electron Compton, photoelectric "
           "absorbed on the spot, pair production re-born as one 0.511 MeV photon of weight 2, "
           "no coherent scattering, no fluorescence, no bremsstrahlung (U-328)")


def tag_e(E: float) -> str:
    return f"{E:g}".replace(".", "p")


def bound_note(name, v):
    """Say plainly when THIS parameter sits on its fit bound (model.py)."""
    lim = {"b": (1.0, 20.0), "c": (0.0, 3.0), "a": (-0.5, 0.5),
           "Xk": (1.0, 60.0), "d": (-2.0, 2.0)}[name]
    for edge, word in zip(lim, ("lower", "upper")):
        if abs(v - edge) < 1e-6 * max(1.0, abs(edge)):
            return (f"; THIS parameter ({name}) is pinned at its {word} fit "
                    f"bound {edge:g}: a bound, not a fitted value")
    return ""


def extrap_note(med, E):
    """Size of the difference OUTSIDE the fit range (1 MeV cases)."""
    if E != 1.0 or med not in _EXTRAP:
        return ""
    lo, hi, b15 = _EXTRAP[med]
    return (f"; extrapolation to 15 mfp is {lo:+.0%} to {hi:+.0%} against the published "
            f"{b15:g} of NUREG/CR-5740 for the equivalent fits")


_EXTRAP = gd.extrap_summary()


# [start: build]
def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source=SRC):
        assert note and source and RETRIEVED
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    for med, E in lb.FIT_CASES:
        case = C.load_case(med, E)
        for x in (1, 2, 4, 7, 10):
            put(f"buildup.{med}.{tag_e(E)}MeV.at_{x}mfp", float(C.b_at(case, x)), "-",
                f"air-kerma buildup factor, isotropic point source, infinite {med}, "
                f"{E:g} MeV; Monte Carlo (shell track-length estimator, settings A-647 tag c); "
                + XS_NOTE + "; statistical error a few percent (see the CSV, not a bound on "
                "the physics-list error)")
    for (med, E), (p, err) in lb.fit_all().items():
        for name, v in zip(("b", "c", "a", "Xk", "d"), p):
            put(f"gp.{med}.{tag_e(E)}MeV.{name}", v, "-",
                f"G-P parameter {name} fitted by least squares on ln B to the book's own "
                f"Monte Carlo points at 0.5-10 mfp (max fit error {err:.1%}); the "
                "coefficients published with ANS-6.4.3 (withdrawn) are not used; valid only inside "
                "0.5-10 mfp" + bound_note(name, v) + extrap_note(med, E)
                + "; the five coefficients are not independently determined "
                "by buildup data over this range")
    mu, mu_a, rows = lk.ch23_kernel()
    for r, x, k23, kb in rows:
        put(f"kernel.water.1p25MeV.bratio.r_{r:g}cm", kb / k23, "-",
            "ratio of the point kernel mu_a exp(-mu r)/(4 pi r^2) B to Chapter 23's "
            "mu_a exp(-mu_a r)/(4 pi r^2); B interpolated in ln E between the 1 and 2 MeV "
            "water runs (tag m); mu_a from NIST water table (tag a)")
    for med in ("water", "concrete", "iron", "lead"):
        md = m.make_medium(med)
        for E in (0.511, 1.0, 2.0):
            put(f"attenuation.{med}.{tag_e(E)}MeV.mu_per_cm_no_coherent", float(md.mu(E)), "1/cm",
                "narrow-beam linear coefficient WITHOUT coherent scattering, element sum of "
                "NIST XCOM partials (tag a), mixture rule; "
                f"{'density ' + format(md.rho, 'g') + ' g/cm3'}"
                + (f"; energy {E:g} MeV: the buildup keys are at 0.5, 1 and 2 MeV, so a "
                   "consumer pairing this 0.511 MeV coefficient with the 0.5 MeV buildup "
                   "keys must name the 0.011 MeV step" if E == 0.511 else ""))
    with open(os.path.join(ROOT, "companion", "ch33", "expected", "albedo.json"),
              encoding="utf-8") as fh:
        al = json.load(fh)
    alb_note = ("dose albedo of a semi-infinite concrete wall for a normal 0.511 MeV "
                f"beam, the book's own Monte Carlo ({al['n_hist']} histories, settings "
                "A-647 tag c; physics list as for the buildup keys); NO published "
                "albedo table was retrieved (U-325), so this is a computed value")
    put("albedo.concrete.0p511MeV.total_response", al["R_response"], "-",
        "total reflected air-kerma response per incident photon, " + alb_note)
    for c_, a_ in zip(al["cos_mid"], al["alpha_per_sr"]):
        put(f"albedo.concrete.0p511MeV.alpha_cos_{tag_e(c_)}", a_, "1/sr",
            f"differential dose albedo per steradian at exit cosine {c_:.2f}; " + alb_note)
    h = m.removal_hydrogen()
    put("removal.H.per_mass", h, "cm2/g",
        "hydrogen removal cross section per unit mass INFERRED from a water value of "
        "0.1030 /cm (Lamarsh and Baratta 2001, Table 10.4, tag b) and the oxygen row of "
        "ORNL-RSIC-26 Table A-1 (tag b); measured value 0.598 +- 0.03 (AECD-3978, Table 2, tag b)")
    for hwt, sig, tr, tvl in ln.removal_scan():
        put(f"removal.concrete.sigma_R.H_{hwt:g}wt", sig, "1/cm",
            "removal cross section of NIST concrete composition with the hydrogen mass "
            "fraction replaced; element values from ORNL-RSIC-26 Table A-1 (tag b); hydrogen "
            "from removal.H.per_mass (tag m); density 2.30 g/cm3 (tag a)")
    return out
# [end: build]


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    out = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    r = C.Report()
    r.line(f"Hand-over: {len(out)} keys, all tag m; JSON carries six fields each.")
    r.line("Chapter-wide convention: tag m (book's own arithmetic); inputs' tags")
    r.line("are named in each note.  Selected keys:")
    sel = [k for k in out if k.endswith("at_4mfp") or "bratio.r_20" in k
           or ("sigma_R.H_" + "0.022") in k or k == "removal.H.per_mass"]
    r.table(["key", "value", "unit"], [[k[:50], out[k]["value"], out[k]["unit"]] for k in sel],
            ["s", ".5g", "s"])
    r.save("companion/ch33/expected/handover.txt")


if __name__ == "__main__":
    main()
