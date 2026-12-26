"""WE 11-12 (N/M): worths of the 2D model against published and Chapter 10
results.

(a) Fresh-element substitutions in the BOL map (SFE-1, SFE-3, CFE-1;
    A-200) against ANL (TECDOC-643 G-1 Table 9, Al-block trap): exact and
    first-order.
(b) Fresh core (all fuel at 0 %): k against ANL and against the Ch 10
    equivalent cylinder; worth of the one-position water trap against fuel
    in that position; a homogenised thermal load in the whole trap
    (0.002 and 0.05 1/cm), in dollars, against Ch 10 (read from the Ch 10
    program outputs, so the comparison follows any re-run of Ch 10).
(c) Trap thermal-group flux phi_2 like for like: this chapter's 2-D model
    against Chapter 10's named hand-over (companion/ch10/expected/
    trap_flux_handover.json, keys source.state.kind.where.axial) and ANL.
"""
from __future__ import annotations

import json
import os

from common import (R, model, hrr_mesh, hrr_solution, eir_fuel, cfe, cell_ranges,
                    core_map)
from homayoun.report import Report, ROOT

LOADS = (0.002, 0.05)


def ch10_numbers() -> dict:
    """k and trap worth (hrr_build.txt), trap-load dollars
    (we10_target_load.txt) from Chapter 10's expected outputs."""
    base = os.path.join(ROOT, "companion", "ch10", "expected")
    out = {}
    for line in open(os.path.join(base, "hrr_build.txt"), encoding="utf-8"):
        if line.startswith("25 fuel + central water trap"):
            k, pcm = line.split()[-2:]
            out["k_fresh"], out["trap_pcm"] = float(k), float(pcm)
    for line in open(os.path.join(base, "we10_target_load.txt"), encoding="utf-8"):
        parts = line.split()
        if parts and parts[0] in (f"{d:.3f}" for d in LOADS):
            out[float(parts[0])] = float(parts[2])
    return out


def ch10_map_row() -> list[float]:
    """k, centre/fuel and trap/fuel of Chapter 10's equivalent cylinder with
    the benchmark burnup map as three rings, read by the name of its row in
    companion/ch10/expected/lesson_w.txt (table N)."""
    path = os.path.join(ROOT, "companion", "ch10", "expected", "lesson_w.txt")
    for line in open(path, encoding="utf-8"):
        if line.startswith("map, 45/25/5 "):
            return [float(v) for v in line.split()[2:5]]
    raise ValueError("row 'map, 45/25/5' not found in " + path)


HANDOVER = os.path.join(ROOT, "companion", "ch10", "expected",
                        "trap_flux_handover.json")


def ch10_handover() -> dict:
    """Chapter 10's named trap-flux hand-over as a flat dict (the same as
    companion/ch10/handover.load(), read here from its JSON so that the
    Chapter 10 modules need not be imported)."""
    d = json.load(open(HANDOVER, encoding="utf-8"))
    flat = {k: v["value"] for k, v in d["fluxes"].items()}
    flat.update(d["ratios"])
    return flat


def trap_flux_rows() -> list:
    """Like-for-like trap phi_2 (n vbar kind): this chapter's 2-D model
    (x-y, BOL map, power-normalised to 10 MW), Chapter 10's 1-D model
    (BOL-interpolated and fresh) and ANL BOL, every Ch 10 / ANL number read
    from the hand-over by its key. Rows name position and axial treatment."""
    import we5_hrr_model as w5
    _, _, _, mine, _, _, _, _ = w5.solve()
    fuel, trap_avg, centre_ax, centre_mid = mine[1], mine[2], mine[3], mine[4]
    h = ch10_handover()
    g = lambda src, st, where, ax: h[f"{src}.{st}.phi2.{where}.{ax}"]
    rows = []
    for label, val, where, ax in (
            ("trap centre, midplane", centre_mid, "trap_centre", "midplane"),
            ("trap centre, axial avg", centre_ax, "trap_centre", "axial_avg"),
            ("trap vol avg, axial avg", trap_avg, "trap_vol_avg", "axial_avg")):
        rows.append((label, val, g("model", "bol_interp", where, ax),
                     g("model", "fresh", where, ax), g("anl", "bol", where, ax)))
    a_fuel = g("anl", "bol", "fuel_avg", "axial_avg")
    rows.append(("fuel avg, axial avg", fuel, a_fuel, a_fuel, a_fuel))
    rows.append(("trap centre/fuel avg", centre_ax / fuel,
                 h["model.bol_interp.trap_centre/fuel_avg"],
                 h["model.fresh.trap_centre/fuel_avg"],
                 h["anl.bol.trap_centre/fuel_avg"]))
    rows.append(("trap vol avg/fuel avg", trap_avg / fuel,
                 h["model.bol_interp.trap_vol_avg/fuel_avg"],
                 h["model.fresh.trap_vol_avg/fuel_avg"],
                 h["anl.bol.trap_vol_avg/fuel_avg"]))
    return rows


def with_cell(mesh, rc, mat):
    """Copy of the mesh with one lattice position given its own material."""
    t = mesh.tags
    n = t["n"]
    cells = cell_ranges(core_map(), n, t["nwx"], t["nwy"])[tuple(rc)]
    mats = list(mesh.mats) + [mat]
    im = mesh.imat.copy()
    im[cells] = len(mats) - 1
    return mesh.with_mats(imat=im, mats=mats)


def fresh_mesh(mesh):
    """Every fuel material at 0 % burnup (CFEs as fresh CFEs)."""
    mats = []
    for m in mesh.mats:
        if m.name.startswith("fuel"):
            mats.append(eir_fuel(0.0))
        elif m.name.startswith("cfe"):
            mats.append(cfe(0.0))
        else:
            mats.append(m)
    return mesh.with_mats(mats=mats)


# [start: solve]
def solve(per_pitch=None):
    s = hrr_solution(per_pitch)
    mesh = s["mesh"]
    ids = R("ch11.element_ids")
    anl = R("hrr_safety11.fresh_substitution_mk")
    subs = []
    names = ("CFE-1", "SFE-1", "SFE-3")
    for name, ref in zip(names, anl):
        rc = ids[name]
        new = cfe(0.0) if name.startswith("CFE") else eir_fuel(0.0)
        p = model.perturb(s, with_cell(mesh, rc, new))
        subs.append((name, 1e3 * p["exact"], 1e3 * p["first"], ref))
    sf = model.solve(fresh_mesh(mesh))
    t_rc = next((r, c) for r, row in enumerate(R("ch11.core_map"))
                for c, tok in enumerate(row.split()) if tok == "T")
    p_trap = model.perturb(sf, with_cell(sf["mesh"], t_rc, eir_fuel(0.0)))
    trap_worth = -p_trap["exact"]            # water trap relative to fuel
    beta = R("hrr.beta_eff")
    loads = []
    for d in LOADS:
        fm = sf["mesh"]
        mats = list(fm.mats)
        i = fm.tags["index"]["trap"]
        mats[i] = model.add_absorption(mats[i], (0.0, d), "trap+target")
        p = model.perturb(sf, fm.with_mats(mats=mats))
        loads.append((d, p["exact"] / beta, p["first"] / beta))
    return subs, sf["k"], trap_worth, loads, ch10_numbers()
# [end: solve]


def main():
    subs, k_fresh, trap_worth, loads, c10 = solve()
    r = Report()
    r.line("(a) fresh element substituted in the BOL core, drho x 1000:")
    r.table(["element", "exact", "first order", "ANL (Al trap)"],
            [list(t) for t in subs], ["s", ".2f", ".2f", ".2f"])
    r.line()
    r.line("(b) fresh core")
    r.kv("k, 2D model", k_fresh, ".5f")
    r.kv("k, Ch 10 equivalent cylinder", c10["k_fresh"], ".5f")
    r.kv("k, ANL x-y diffusion", R("hrr_anl.keff_leu_fresh"), ".5f")
    r.kv("water trap vs fuel, 2D model", model.pcm(trap_worth), ".0f", "pcm")
    r.kv("water trap vs fuel, Ch 10", c10["trap_pcm"], ".0f", "pcm")
    r.table(["trap load 1/cm", "2D exact $", "2D first $", "Ch 10 $"],
            [[d, e, f, c10[d]] for d, e, f in loads], [".3f", ".3f", ".3f", ".3f"])
    r.line()
    r.line("(c) trap thermal-group flux phi_2 (n vbar kind), 10 MW, 1/(cm2 s)")
    r.line("    Ch 11: 2-D x-y, BOL map, power-normalised")
    r.line("    Ch 10: 1-D cylinder anchored to the ANL fuel average")
    r.line("    (hand-over keys model.bol_interp / model.fresh)")
    r.line("    ANL: TECDOC-233 Table 11, BOL (key anl.bol)")
    rows = trap_flux_rows()
    r.table(["quantity", "Ch 11", "Ch10 BOL", "Ch10 fresh", "ANL BOL"],
            [list(t) for t in rows], ["s", ".4g", ".4g", ".4g", ".4g"])
    r.line("ratio to ANL BOL:")
    r.table(["quantity", "Ch 11", "Ch10 BOL", "Ch10 fresh"],
            [[q, a / d, b / d, c / d] for q, a, b, c, d in rows],
            ["s", ".3f", ".3f", ".3f"])
    q, a, b, c, d = rows[0]
    r.kv("Ch 11 / Ch 10 BOL, trap centre midplane", a / b, ".3f")
    q, a, b, c, d = rows[1]
    r.kv("Ch 11 / Ch 10 BOL, trap centre axial avg", a / b, ".3f")
    r.line()
    r.line("Same constants and burnup map; Chapter 10 has three rings of fuel")
    r.line("in an equivalent cylinder (lesson_w, row 'map, 45/25/5')")
    k10, c10m, m10 = ch10_map_row()
    q, a, *_ = rows[4]
    r.table(["model", "k", "centre/fuel", "mean/fuel"],
            [["Ch 10, cylinder", k10, c10m, m10],
             ["Ch 11, x-y", hrr_solution()["k"], a, rows[5][1]]],
            ["s", ".4f", ".2f", ".2f"])
    r.kv("centre/fuel, Ch 11 / Ch 10", a / c10m, ".3f")
    r.line()
    r.line("Ratio to the reference with 12 and with 6 cells per pitch")
    coarse_subs, _, coarse_trap, coarse_loads, _ = solve(6)
    rows = [[n, e / a, ce / a] for (n, e, _, a), (_, ce, _, _)
            in zip(subs, coarse_subs)]
    rows.append(["water trap", -model.pcm(trap_worth) / -c10["trap_pcm"],
                 -model.pcm(coarse_trap) / -c10["trap_pcm"]])
    rows += [[f"load {d:g}", e / c10[d], ce / c10[d]]
             for (d, e, _), (_, ce, _) in zip(loads, coarse_loads)]
    r.table(["change", "12 cells", "6 cells"], rows, ["s", ".2f", ".2f"])
    r.save("companion/ch11/expected/we12_crosscheck.txt")


if __name__ == "__main__":
    main()
