"""Chapter 10 trap-flux hand-over to Chapters 11, 25, 26 (read by name).

Every number carries five explicit labels so that no reader has to guess:

    source . core state . flux kind . where . axial treatment

source      anl    = TECDOC-233 App. F-1 Table 11 (DIF2D x-y, register
                     hrr_anl.flux_leu_bol / _eol, fields listed there)
            model  = Chapter 10's 1-D equivalent cylinder (hrr_solve) with
                     its trap/fuel ratios anchored to ANL's BOL fuel-region
                     average thermal flux 4.4719e13 (lesson h-positions)
state       fresh      = all fuel at 0 % burnup (model; ANL k only)
            bol        = ANL start of cycle (mixed burnup, map mean 24.2 %)
            eol        = ANL end of cycle
            bol_interp = model ratios interpolated linearly in burnup between
                         the uniform 9.94 % and 29.29 % rows to 24.2 %
                         (teaching estimate of the core-state effect)
kind        phi2   = thermal group (< 0.625 eV) of n*vbar kind (D-904)
            phi_th = n_th*v0 (2200 m/s flux; Chapter 6 conversion factors)
where       fuel_avg       = average over all regions containing fuel
                             (ANL's "core", TECDOC-233 p. F-1.4)
            trap_vol_avg   = average over the trap position
            trap_centre    = trap centre line
axial       axial_avg = averaged over the chopped cosine (H 60, H_ext 76 cm)
            midplane  = core midplane; midplane = axial_avg / 0.7627

Every flux key carries the six-field D-929/D-936 schema
{value, unit, note, tag, source, retrieved}: anl.* are (ب) read from
IAEA-TECDOC-233 App. F-1 Table 11, anl.*.phi_th.* are (ج) because the
Chapter 6 teaching spectrum converts them (D-933), and model.* are (م),
this book's arithmetic, with each input's own tag named in the note. The
`ratios` block stays bare floats: ten consumer files read them as floats.

Writes expected/trap_flux_handover.txt and expected/trap_flux_handover.json.
Use:  import handover; handover.load()["model.fresh.phi2.trap_centre.midplane"]
"""
from __future__ import annotations

import json
import os

from homayoun.report import Report, ROOT

JSON = os.path.join(ROOT, "companion", "ch10", "expected",
                    "trap_flux_handover.json")

# D-929 asks for ONE retrieval convention per chapter, stated. There are
# two kinds of key here, so there are two dates and each says what it is:
#   READ_ANL  -- the date the benchmark document was read, as recorded in
#                register ch10 hrr_anl.flux_leu_bol's own note.
#   COMPUTED  -- the date this generator last ran and confirmed the
#                model numbers, which is what `retrieved` means for a
#                computed key (Chapter 40's convention).
READ_ANL = "2026-11-21"
COMPUTED = "2026-12-03"
MODEL_SRC = ("Chapter 10 hrr_solve, the 1-D equivalent cylinder, with its "
             "trap/fuel ratios anchored to ANL's BOL fuel-region average "
             "thermal flux 4.4719e13 (IAEA-TECDOC-233 App. F-1 Table 11, "
             "column 3); lesson sec-ch10-h-positions")


# [start: build]
def build() -> dict:
    import lessons
    import lessons_v
    from common import data
    a = lessons.anchor()
    rows, mean, interp, _ = lessons_v.state()
    c6 = lessons_v.ch06_values()
    ax = a["axial"]
    core = a["core"]
    out = {}

    def put(name, value, note, tag, source):
        assert note and source and tag in ("a", "b", "c", "m")
        out[name] = {"value": float(value), "unit": "n/(cm2 s)",
                     "note": note, "tag": tag, "source": source,
                     "retrieved": READ_ANL if tag == "b" else COMPUTED}

    for st in ("bol", "eol"):
        f = data.reg(f"hrr_anl.flux_leu_{st}")
        src = f"ANL Table 11, hrr_anl.flux_leu_{st}"
        doc = ("IAEA-TECDOC-233 App. F-1 Table 11, via register "
               f"hrr_anl.flux_leu_{st} (tag b); column order in its `fields`")
        for i, where in ((3, "fuel_avg.axial_avg"),
                         (4, "trap_vol_avg.axial_avg"),
                         (5, "trap_centre.axial_avg"),
                         (6, "trap_centre.midplane")):
            put(f"anl.{st}.phi2.{where}", f[i], src + f"[{i}]",
                "b", doc)
    # D-933 ruled on this pair by name: phi_th traces back to ANL, so it
    # LOOKS like benchmark data, and it is the Chapter 10 conversion of
    # ANL's phi2 with the Chapter 6 TEACHING spectrum -- which makes it
    # (ج), not (ب). It was published as (ب) in four consumer chapters
    # before that ruling. The newer D-936 vocabulary would argue (م),
    # 'the book's own arithmetic'; (ج) is kept because four chapters now
    # PRINT (ج) for it and one datum may not carry two tags (D-933(e)).
    th_src = ("Chapter 6 lesson sec-ch06-f-composite: ANL thermal group "
              "split into a Maxwellian plus a joined 1/E tail; register "
              "ch06 phi_th / f_ratio, A-100 (trap f computed, Chapter 17 "
              "Monte Carlo), A-102")
    put("anl.bol.phi_th.fuel_avg.axial_avg", c6["core_th"],
        "Chapter 6 lesson_benchmark (1/E tail removed); inputs: ANL "
        "thermal group (b) and the Chapter 6 teaching spectrum (c)",
        "c", th_src)
    # f of the trap is read from the register (A-100), so this note cannot
    # drift from the value (D-929(b)). Since 2026-12-11 it is 23, the
    # book's own Monte Carlo mean over the water-filled trap (m); the key
    # stays (c) because the conversion still rests on the Chapter 6
    # teaching join of the Maxwellian and the 1/E tail at 5 kT (A-102).
    f_trap = data.reg("spectra06.f_ratio")[
        list(data.reg("spectra06.positions")).index("flux trap")]
    put("anl.bol.phi_th.trap_vol_avg.axial_avg", c6["trap_th"],
        f"Chapter 6 lesson_benchmark (f = {f_trap:g}); inputs: ANL thermal "
        f"group (b), f = {f_trap:g} (m: volume mean of the water-filled "
        "trap from the book's continuous-energy Monte Carlo, Chapter 17; "
        "the benchmark publishes no spectrum at any irradiation position, "
        "U-051) and the Chapter 6 join at 5 kT (c, A-102)",
        "c", th_src)
    anchor = ("model ratio x ANL BOL fuel-region average phi2; inputs: "
              "Chapter 10 model ratio (m) and ANL phi2 (b)")
    cases = (("fresh", rows["bu0"][1], rows["bu0"][2]),
             ("bol_interp", interp[0], interp[1]))
    for st, tr, cr in cases:
        put(f"model.{st}.phi2.trap_vol_avg.axial_avg", tr * core, anchor,
            "m", MODEL_SRC)
        put(f"model.{st}.phi2.trap_vol_avg.midplane", tr * core / ax,
            anchor + "; / 0.7627 (cosine shape assumed)", "m", MODEL_SRC)
        put(f"model.{st}.phi2.trap_centre.axial_avg", cr * core, anchor,
            "m", MODEL_SRC)
        put(f"model.{st}.phi2.trap_centre.midplane", cr * core / ax,
            anchor + "; / 0.7627", "m", MODEL_SRC)
    k6 = c6["trap_th"] / data.reg("hrr_anl.flux_leu_bol")[4]
    put("model.fresh.phi_th.trap_vol_avg.axial_avg", rows["bu0"][1] * core
        * k6, f"model fresh phi2 x Chapter 6 trap factor {k6:.4f}; inputs: "
        "model ratio (m), ANL fuel-region average (b), Chapter 6 trap "
        "factor (c)", "m", MODEL_SRC)
    ratios = {"model.fresh.trap_centre/fuel_avg": rows["bu0"][2],
              "model.fresh.trap_vol_avg/fuel_avg": rows["bu0"][1],
              "model.bol_interp.trap_centre/fuel_avg": interp[1],
              "model.bol_interp.trap_vol_avg/fuel_avg": interp[0],
              "anl.bol.trap_centre/fuel_avg":
                  data.reg("hrr_anl.flux_leu_bol")[5] / core,
              "anl.bol.trap_vol_avg/fuel_avg": a["trap_anl"] / core,
              "axial_avg/midplane": ax,
              "bol_map_mean_burnup_pct": mean}
    return {"fluxes": out, "ratios": ratios}
# [end: build]


def load() -> dict:
    """Named fluxes and ratios as one flat dict (reads the JSON)."""
    d = json.load(open(JSON, encoding="utf-8"))
    flat = {k: v["value"] for k, v in d["fluxes"].items()}
    flat.update(d["ratios"])
    return flat


def main():
    d = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    r = Report()
    r.line("Trap-flux hand-over (names: source.state.kind.where.axial)")
    r.line("phi2 = thermal group n vbar; phi_th = n_th v0 (D-904)")
    # D-932(f): the tag column STAYS (four characters, and it is how a
    # falsely-(ب) key gets caught); the source column is the 75-character
    # overflow risk and is dropped. The JSON keeps all six fields.
    r.table(["name", "value", "tag"],
            [[k, v["value"], v["tag"]] for k, v in d["fluxes"].items()],
            ["s", ".4e", "s"])
    r.line()
    r.table(["ratio", "value"], [[k, v] for k, v in d["ratios"].items()],
            ["s", ".4f"])
    r.save("companion/ch10/expected/trap_flux_handover.txt")


if __name__ == "__main__":
    main()
